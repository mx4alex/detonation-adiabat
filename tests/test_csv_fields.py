import unittest
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import ClassVar

from detonation_adiabat import DEFAULT_DATA
from detonation_adiabat.curves import load_mixture, read_states
from detonation_adiabat.shomate import load_gases
from detonation_adiabat.thermo_data import Species, load_reference_properties, load_species
from tests.csv_helpers import read_rows, write_rows


class CsvInputTests(unittest.TestCase):
    species: ClassVar[dict[str, Species]]

    @classmethod
    def setUpClass(cls) -> None:
        cls.species = load_species(DEFAULT_DATA / "gas_intervals.csv")

    def setUp(self) -> None:
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def test_mixture_is_independent_of_row_order(self) -> None:
        original = load_mixture(DEFAULT_DATA / "mixture.csv", self.species)
        header, *components = read_rows(DEFAULT_DATA / "mixture.csv")
        path = write_rows(self.directory / "mixture.csv", [header, *reversed(components)])
        reordered = load_mixture(path, self.species)
        self.assertTrue(
            isclose(original.specific_gas_constant, reordered.specific_gas_constant, rel_tol=1e-12)
        )
        self.assertTrue(
            isclose(
                original.thermal_enthalpy(1200), reordered.thermal_enthalpy(1200), rel_tol=1e-12
            )
        )

    def test_missing_component(self) -> None:
        header, *components = read_rows(DEFAULT_DATA / "mixture.csv")
        gas_column = header.index("gas")
        rows = [header, *(row for row in components if row[gas_column] != "O2")]
        path = write_rows(self.directory / "mixture.csv", rows)
        with self.assertRaises(ValueError):
            load_mixture(path, self.species)

    def test_duplicate_component(self) -> None:
        rows = read_rows(DEFAULT_DATA / "mixture.csv")
        path = write_rows(self.directory / "mixture.csv", [*rows, rows[1]])
        with self.assertRaises(ValueError):
            load_mixture(path, self.species)

    def test_missing_column(self) -> None:
        rows = read_rows(DEFAULT_DATA / "shomate.csv")
        column_index = rows[0].index("Tref_K")
        for row in rows:
            del row[column_index]
        path = write_rows(self.directory / "shomate.csv", rows)
        with self.assertRaises(ValueError):
            load_gases(path)

    def test_zero_width_temperature_interval(self) -> None:
        rows = read_rows(DEFAULT_DATA / "gas_intervals.csv")
        header, first_row = rows[:2]
        first_row[header.index("Tmax_K")] = first_row[header.index("Tmin_K")]
        path = write_rows(self.directory / "gas_intervals.csv", rows)
        with self.assertRaises(ValueError):
            load_species(path)

    def test_nonfinite_reference_value(self) -> None:
        rows = read_rows(DEFAULT_DATA / "thermo_control.csv")
        rows[1][rows[0].index("Cp_J_molK")] = "NaN"
        path = write_rows(self.directory / "thermo_control.csv", rows)
        with self.assertRaises(ValueError):
            list(load_reference_properties(path))

    def test_nonfinite_state_value(self) -> None:
        rows = read_rows(DEFAULT_DATA / "frozen_states.csv")
        rows[1][rows[0].index("v_m3_kg")] = "inf"
        path = write_rows(self.directory / "frozen_states.csv", rows)
        with self.assertRaises(ValueError):
            read_states(path)

    def test_shomate_is_independent_of_column_order(self) -> None:
        name = "shomate.csv"
        reordered = [row[::-1] for row in read_rows(DEFAULT_DATA / name)]
        path = write_rows(self.directory / name, reordered)
        self.assertEqual(load_gases(path), load_gases(DEFAULT_DATA / name))

    def test_duplicate_column(self) -> None:
        name = "shomate.csv"
        rows = [[*row, row[0]] for row in read_rows(DEFAULT_DATA / name)]
        path = write_rows(self.directory / name, rows)
        with self.assertRaises(ValueError):
            load_gases(path)

    def test_invalid_rows(self) -> None:
        name = "shomate.csv"
        header, first_row = read_rows(DEFAULT_DATA / name)[:2]
        invalid_tables = {
            "empty": [],
            "no data": [header],
            "too short": [header, first_row[:-1]],
            "too long": [header, [*first_row, "0"]],
            "blank field": [header, [*first_row[:-1], "  "]],
            "not a number": [header, [*first_row[:-1], "invalid"]],
        }
        for case, rows in invalid_tables.items():
            path = write_rows(self.directory / name, rows)
            with self.subTest(case=case), self.assertRaises(ValueError):
                load_gases(path)

    def test_malformed_csv_reports_source_location(self) -> None:
        path = self.directory / "shomate.csv"
        header = read_rows(DEFAULT_DATA / path.name)[0]
        write_rows(path, [header])
        with path.open("a", encoding="utf-8") as stream:
            stream.write('"unterminated')
        with self.assertRaisesRegex(ValueError, r"shomate\.csv, строка 2"):
            load_gases(path)

    def test_invalid_encoding_is_reported_as_input_error(self) -> None:
        path = self.directory / "shomate.csv"
        path.write_bytes(b"\xff")
        with self.assertRaisesRegex(ValueError, r"shomate\.csv.*UTF-8"):
            load_gases(path)
