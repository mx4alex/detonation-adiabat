import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import ClassVar

from detonation_adiabat import DEFAULT_DATA, run
from detonation_adiabat.curves import find_chapman_jouguet_index, load_mixture, read_states
from detonation_adiabat.shomate import ShomateGas, load_gases
from detonation_adiabat.thermo_data import Species, load_species


class ThermodynamicsTests(unittest.TestCase):
    shomate_gases: ClassVar[dict[str, ShomateGas]]
    species: ClassVar[dict[str, Species]]

    @classmethod
    def setUpClass(cls) -> None:
        cls.shomate_gases = load_gases(DEFAULT_DATA / "shomate.csv")
        cls.species = load_species(DEFAULT_DATA / "gas_intervals.csv")

    def test_shomate_matches_reference_enthalpy_and_entropy(self) -> None:
        for formula, gas in self.shomate_gases.items():
            with self.subTest(gas=formula):
                properties = gas.evaluate(gas.reference_temperature)
                self.assertEqual(properties.entropy, gas.reference_entropy)
                self.assertEqual(properties.enthalpy, gas.reference_enthalpy)

    def test_shomate_coefficient_order(self) -> None:
        """При 1000 К перестановка коэффициентов c и d не влияет на теплоёмкость."""
        gas = self.shomate_gases["H2O"]
        swapped_gas = replace(gas, c=gas.d, d=gas.c)
        self.assertAlmostEqual(gas.evaluate(1000).cp, swapped_gas.evaluate(1000).cp, places=11)
        cp_difference = gas.evaluate(400).cp - swapped_gas.evaluate(400).cp
        self.assertAlmostEqual(cp_difference, 10.680, places=3)

    def test_hydrogen_interval_boundary(self) -> None:
        hydrogen = self.species["H2"]
        for temperature, expected_cp in (
            (599.99, 29.3013018),
            (600.00, 29.3013211),
            (600.01, 29.3012999),
        ):
            with self.subTest(temperature=temperature):
                self.assertAlmostEqual(hydrogen.evaluate(temperature).cp, expected_cp, delta=5e-8)
        self.assertGreater(abs(hydrogen.evaluate(600).cp - 29.3013119), 9e-6)

    def test_extrapolation_is_explicit(self) -> None:
        for formula, gas in self.species.items():
            for temperature, boundary_temperature in (
                (gas.min_temperature - 1, gas.min_temperature),
                (gas.max_temperature + 1, gas.max_temperature),
            ):
                with self.subTest(gas=formula, temperature=temperature):
                    with self.assertRaises(ValueError):
                        gas.evaluate(temperature)
                    extrapolated = gas.evaluate(temperature, extend=True)
                    self.assertEqual(extrapolated.cp, gas.evaluate(boundary_temperature).cp)

            for invalid in (0.0, -1.0, float("nan")):
                with self.subTest(gas=formula, temperature=invalid), self.assertRaises(ValueError):
                    gas.evaluate(invalid, extend=True)

        with self.assertRaises(ValueError):
            self.shomate_gases["CO2"].evaluate(1500.01)

    def test_thermodynamic_derivatives(self) -> None:
        """Сопоставить теплоёмкость с производными энтальпии и энтропии."""
        temperature = 1200.0
        temperature_step = 0.01
        models: list[tuple[str, Species | ShomateGas]] = [
            *self.species.items(),
            *self.shomate_gases.items(),
        ]
        for formula, gas in models:
            with self.subTest(gas=formula, model=type(gas).__name__):
                cp = gas.evaluate(temperature).cp
                lower = gas.evaluate(temperature - temperature_step)
                upper = gas.evaluate(temperature + temperature_step)
                cp_from_enthalpy = (upper.enthalpy - lower.enthalpy) / (2 * temperature_step)
                cp_from_entropy = (
                    (upper.entropy - lower.entropy) * temperature / (2 * temperature_step)
                )
                self.assertAlmostEqual(cp_from_enthalpy, cp, delta=1e-7)
                self.assertAlmostEqual(cp_from_entropy, cp, delta=1e-7)

    def test_frozen_mixture_matches_tabulated_states(self) -> None:
        mixture = load_mixture(DEFAULT_DATA / "mixture.csv", self.species)
        initial_specific_volume = mixture.specific_volume(
            mixture.initial_pressure, mixture.initial_temperature
        )
        self.assertAlmostEqual(initial_specific_volume, 1.177095947595, places=10)
        for state in read_states(DEFAULT_DATA / "frozen_states.csv"):
            with self.subTest(pressure=state.pressure):
                temperature, specific_volume = mixture.solve_at_pressure(state.pressure)
                self.assertLess(abs(mixture.energy_residual(state.pressure, temperature)), 1e-6)
                self.assertAlmostEqual(temperature, state.temperature, delta=1e-8)
                self.assertAlmostEqual(specific_volume, state.specific_volume, delta=1e-11)

    def test_chapman_jouguet_index(self) -> None:
        states = read_states(DEFAULT_DATA / "equilibrium_states.csv")
        cj_index = find_chapman_jouguet_index(states)
        self.assertEqual(cj_index + 1, 19)
        self.assertEqual(states[cj_index].wave_speed, min(state.wave_speed for state in states))
        self.assertAlmostEqual(states[cj_index].speed_residual, 4.586e-6, delta=1e-11)

    def test_output_files_and_row_counts(self) -> None:
        with TemporaryDirectory() as directory:
            output = Path(directory)
            summary = run(DEFAULT_DATA, output)
            self.assertEqual((output / "results.txt").read_text(encoding="utf-8"), summary)
            self.assertEqual({path.name for path in output.glob("*.svg")}, {"water.svg", "pv.svg"})
            expected_row_counts = {
                "thermo": 1827,
                "water": 6,
                "nir": 12,
                "frozen": 102,
                "equilibrium": 49,
                "balances": 151,
                "comparison": 48,
                "wave": 3,
            }
            for name, count in expected_row_counts.items():
                path = output / f"{name}.csv"
                with self.subTest(file=path.name), path.open(encoding="utf-8-sig") as stream:
                    self.assertEqual(sum(1 for _ in stream) - 1, count)
