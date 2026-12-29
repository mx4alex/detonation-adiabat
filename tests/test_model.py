import unittest
from dataclasses import replace
from itertools import pairwise
from math import fsum, log
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import ClassVar
from xml.etree import ElementTree

from detonation_adiabat import DEFAULT_DATA, run, verify
from detonation_adiabat.balances import check_states
from detonation_adiabat.curves import (
    FrozenMixture,
    TabulatedState,
    find_chapman_jouguet_index,
    load_mixture,
    read_states,
)
from detonation_adiabat.mixture import IdealGasMixture
from detonation_adiabat.shomate import load_gases, load_shomate_reference
from detonation_adiabat.thermo_data import Species, load_species
from tests.csv_helpers import read_rows, write_rows


class ModelTests(unittest.TestCase):
    species: ClassVar[dict[str, Species]]
    initial: ClassVar[FrozenMixture]
    products: ClassVar[list[TabulatedState]]

    @classmethod
    def setUpClass(cls) -> None:
        cls.species = load_species(DEFAULT_DATA / "gas_intervals.csv")
        cls.initial = load_mixture(DEFAULT_DATA / "mixture.csv", cls.species)
        cls.products = read_states(DEFAULT_DATA / "equilibrium_states.csv")

    def test_shomate_integrals_by_simpson_rule(self) -> None:
        for gas in load_gases(DEFAULT_DATA / "shomate.csv").values():
            for temperature in range(400, 1401, 200):
                n = 512
                step = (temperature - gas.reference_temperature) / n
                heat, entropy = 0.0, 0.0
                for i in range(n + 1):
                    t = gas.reference_temperature + i * step
                    weight = 1 if i in (0, n) else 4 if i % 2 else 2
                    value = weight * gas.evaluate(t).cp
                    heat += value
                    entropy += value / t
                state = gas.evaluate(temperature)
                self.assertAlmostEqual(
                    state.enthalpy - gas.reference_enthalpy, step * heat / 3, delta=2e-6
                )
                self.assertAlmostEqual(
                    state.entropy - gas.reference_entropy, step * entropy / 3, delta=1e-8
                )

    def test_inconsistent_reference_differences(self) -> None:
        header, *rows = read_rows(DEFAULT_DATA / "nir_control.csv")
        with TemporaryDirectory() as directory:
            for field in ("Cp_tab_J_molK", "S_tab_J_molK", "h_tab_J_mol"):
                record = rows[0].copy()
                record[header.index(field)] = "0"
                path = write_rows(Path(directory) / "nir_control.csv", [header, record])
                with self.subTest(field=field), self.assertRaises(ArithmeticError):
                    list(load_shomate_reference(path))

    def test_all_six_interval_junctions(self) -> None:
        count = 0
        for gas in self.species.values():
            for number, (lower, upper) in enumerate(pairwise(gas._intervals), 1):
                count += 1
                t = lower.max_temperature
                self.assertEqual(gas.interval_number(t), number)
                self.assertEqual(gas.interval_number(t + 0.01), number + 1)
                for left, right, tolerance in zip(
                    lower.evaluate(t), upper.evaluate(t), (1e-5, 5e-5, 0.004), strict=True
                ):
                    self.assertAlmostEqual(left, right, delta=tolerance)
        self.assertEqual(count, 6)

    def test_derivative_of_reduced_potential_inside_each_interval(self) -> None:
        for gas in self.species.values():
            for interval in gas._intervals:
                t = (interval.min_temperature + interval.max_temperature) / 2
                step = t * 1e-5
                d_phi = (gas.evaluate(t + step).phi - gas.evaluate(t - step).phi) / (2 * step)
                self.assertAlmostEqual(t**2 * d_phi, gas.evaluate(t).enthalpy, delta=1e-4)

    def test_entropy_and_heat_outside_intervals(self) -> None:
        for gas in self.species.values():
            for boundary, factor in ((gas.min_temperature, 0.5), (gas.max_temperature, 1.5)):
                base = gas.evaluate(boundary)
                extended = gas.evaluate(boundary * factor, extend=True)
                self.assertAlmostEqual(extended.entropy - base.entropy, base.cp * log(factor))
                self.assertAlmostEqual(
                    extended.enthalpy - base.enthalpy, base.cp * boundary * (factor - 1)
                )

    def test_pure_gas_and_dalton_pressure_correction(self) -> None:
        gas = self.species["H2O"]
        pure = IdealGasMixture(((gas, 1 / gas.molar_mass),))
        standard = pure.properties(101325, 1200)
        self.assertAlmostEqual(standard.entropy * gas.molar_mass, gas.evaluate(1200).entropy)
        self.assertAlmostEqual(
            standard.enthalpy * gas.molar_mass, gas.evaluate(1200).enthalpy - 241814 - 9908
        )
        first = self.initial.properties(101325, 1200)
        second = self.initial.properties(202650, 1200)
        self.assertEqual(first.enthalpy, second.enthalpy)
        self.assertAlmostEqual(
            first.entropy - second.entropy, self.initial.specific_gas_constant * log(2)
        )

    def test_heat_capacity_and_gibbs_identity(self) -> None:
        pressure, t, step = 210000.0, 850.0, 0.01
        props = self.initial.properties(pressure, t)
        left = self.initial.properties(pressure, t - step)
        right = self.initial.properties(pressure, t + step)
        self.assertAlmostEqual(
            (right.enthalpy - left.enthalpy) / (2 * step), props.frozen_cp, delta=1e-5
        )
        gibbs = fsum(
            amount * props.chemical_potentials[gas.formula]
            for gas, amount in self.initial.components
        )
        self.assertAlmostEqual(gibbs, props.enthalpy - t * props.entropy, delta=1e-7)

    def test_atom_conservation_and_equilibrium(self) -> None:
        result = verify().mixture
        self.assertEqual(len(result.product_checks), 49)
        self.assertEqual(len(result.frozen_checks), 102)
        for check in result.product_checks:
            self.assertLess(check.atom_error, 2e-10)
            self.assertLess(abs(check.energy_residual), 0.0003)
            self.assertIsNotNone(check.equilibrium_residual)
            self.assertLess(float(check.equilibrium_residual or 0), 6e-5)
        for check in result.frozen_checks:
            self.assertIsNone(check.equilibrium_residual)

    def test_inconsistent_equilibrium_is_rejected(self) -> None:
        species = self.species.copy()
        water = species["H2O"]
        species["H2O"] = replace(water, enthalpy_offset=water.enthalpy_offset + 1)
        with self.assertRaisesRegex(ArithmeticError, "химическое равновесие"):
            check_states(self.initial, self.products, product_species=species)

    def test_corrupted_states_away_from_cj_are_rejected(self) -> None:
        first = self.products[0]
        for field in ("flow_speed", "wave_speed", "entropy", "enthalpy", "specific_volume"):
            bad_state = replace(first, **{field: getattr(first, field) - 1e-2})
            with self.subTest(field=field), self.assertRaises(ArithmeticError):
                check_states(self.initial, [bad_state], product_species=self.species)

    def test_expansion_branch_is_rejected(self) -> None:
        expanded = replace(self.products[0], specific_volume=self.initial.initial_volume + 0.1)
        with self.assertRaisesRegex(ValueError, "ветви сжатия"):
            check_states(self.initial, [expanded], product_species=self.species)

    def test_reversed_sonic_transition_is_rejected(self) -> None:
        states = self.products.copy()
        for index in (17, 19):
            state = states[index]
            states[index] = replace(
                state,
                equilibrium_sound_speed=state.equilibrium_sound_speed + 2 * state.speed_residual,
            )
        with self.assertRaises(ArithmeticError):
            find_chapman_jouguet_index(states)

    def test_michelson_line_passes_through_initial_and_selected_states(self) -> None:
        state = self.products[18]
        line = self.initial.michelson_line(state.wave_speed)
        self.assertEqual(
            line.pressure_at(self.initial.initial_volume), self.initial.initial_pressure
        )
        self.assertAlmostEqual(line.pressure_at(state.specific_volume), state.pressure, delta=1e-5)

    def test_comparison_uses_only_common_pressures(self) -> None:
        result = verify().mixture
        pairs = result.common_pressures
        self.assertEqual(len(pairs), 48)
        self.assertNotIn(result.cj_state.pressure, {item.pressure for item in pairs})
        self.assertTrue(
            all(x.temperature_difference > 0 and x.volume_difference > 0 for x in pairs)
        )

    def test_state_behind_front_is_second_intersection(self) -> None:
        result = verify().mixture
        p, t, v = result.front
        self.assertAlmostEqual(p, 2804360.225, delta=0.001)
        self.assertAlmostEqual(t, 1540.877179, delta=1e-6)
        self.assertLess(v, result.cj_state.specific_volume)
        self.assertLess(abs(self.initial.energy_residual(p, t)), 1e-6)
        self.assertAlmostEqual(result.cj_line.pressure_at(v), p, delta=1e-5)
        self.assertAlmostEqual(
            self.initial.wave_speed(p, v), result.cj_state.wave_speed, delta=1e-7
        )
        pair = next(x for x in result.common_pressures if x.pressure == self.products[17].pressure)
        self.assertAlmostEqual(pair.frozen_speed, 1488.68, places=2)
        self.assertAlmostEqual(pair.product_speed, 1976.58, places=2)

    def test_bad_front_brackets(self) -> None:
        speed = self.products[18].wave_speed
        for low, high in [
            (self.initial.initial_pressure, 5e6),
            (2e5, 1e6),
            (3e6, 4e6),
        ]:
            with self.subTest(low=low), self.assertRaises(ValueError):
                self.initial.front_at_speed(speed, low, high)

    def test_scale_invariance_and_rest_frame(self) -> None:
        header, *rows = read_rows(DEFAULT_DATA / "mixture.csv")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "mixture.csv"
            amount = header.index("amount_mol")
            for row in rows:
                row[amount] = str(10 * float(row[amount]))
            scaled = load_mixture(write_rows(path, [header, *rows]), self.species)
            self.assertAlmostEqual(self.initial.initial_volume, scaled.initial_volume)
            for row in rows:
                row[header.index("u0_m_s")] = "1"
            with self.assertRaisesRegex(ValueError, "покоиться"):
                load_mixture(write_rows(path, [header, *rows]), self.species)

    def test_report_outputs(self) -> None:
        with TemporaryDirectory() as directory:
            out = Path(directory)
            run(out=out)
            svg = ElementTree.parse(out / "pv.svg")
            self.assertEqual(len(svg.findall("{*}circle")), 3)
            self.assertIn("Прямая Михельсона", "".join(svg.getroot().itertext()))
            header, *rows = read_rows(out / "thermo.csv")
            intervals = {
                float(row[1]): int(row[header.index("interval")]) for row in rows if row[0] == "H2"
            }
            self.assertEqual([intervals[t] for t in (599.99, 600, 600.01)], [1, 1, 2])
            header, *rows = read_rows(out / "nir.csv")
            for row in rows:
                for key in ("Cp", "S", "h"):
                    delta = float(row[header.index(key)]) - float(row[header.index(key + "_tab")])
                    self.assertAlmostEqual(delta, float(row[header.index("d" + key)]))
