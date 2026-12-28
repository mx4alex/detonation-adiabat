import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from detonation_adiabat import DEFAULT_DATA, run, verify
from detonation_adiabat.reporting import format_summary
from tests.csv_helpers import read_rows, write_rows


class VerificationTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.data = shutil.copytree(DEFAULT_DATA, self.root / "data")
        self.output = self.root / "results"

    def test_verify_returns_results_without_publishing(self) -> None:
        with patch("detonation_adiabat.verification.write_report") as writer:
            result = verify(self.data)
        writer.assert_not_called()
        self.assertEqual(list(self.root.iterdir()), [self.data])
        self.assertEqual(len(result.shomate), 12)
        self.assertEqual(len(result.water), 6)
        self.assertEqual(sum(row.region == "inside" for row in result.intervals), 120)
        self.assertEqual(result.mixture.cj_index, 18)
        self.assertEqual(format_summary(result), run(data=self.data, out=self.output))

    def test_incorrect_control_value_prevents_publication(self) -> None:
        path = self.data / "nir_control.csv"
        rows = read_rows(path)
        rows[1][rows[0].index("Cp_calc_J_molK")] = "0"
        write_rows(path, rows)
        with self.assertRaises(ArithmeticError):
            run(data=self.data, out=self.output)
        self.assertFalse(self.output.exists())

    def test_control_points_may_be_reordered_but_not_duplicated(self) -> None:
        path = self.data / "nir_control.csv"
        header, *points = read_rows(path)
        write_rows(path, [header, *reversed(points)])
        run(data=self.data, out=self.output)
        comparison = self.output / "nir.csv"
        previous = comparison.read_bytes()
        write_rows(path, [header, *points, points[0]])
        with self.assertRaises(ValueError):
            run(data=self.data, out=self.output)
        self.assertEqual(comparison.read_bytes(), previous)

    def test_missing_reference_row_is_rejected(self) -> None:
        path = self.data / "thermo_control.csv"
        write_rows(path, read_rows(path)[:-1])
        with self.assertRaises(ValueError):
            run(data=self.data, out=self.output)
        self.assertFalse(self.output.exists())

    def test_late_mismatch_preserves_previous_results(self) -> None:
        self.output.mkdir()
        previous = self.output / "nir.csv"
        previous.write_bytes(b"previous")
        path = self.data / "frozen_states.csv"
        rows = read_rows(path)
        rows[-1][rows[0].index("T_K")] = "1"
        write_rows(path, rows)
        with self.assertRaises(ArithmeticError):
            run(data=self.data, out=self.output)
        self.assertEqual(list(self.output.iterdir()), [previous])
        self.assertEqual(previous.read_bytes(), b"previous")

    def test_plot_failure_does_not_replace_files(self) -> None:
        self.output.mkdir()
        previous = self.output / "results.txt"
        previous.write_bytes(b"previous")
        with (
            patch("detonation_adiabat.reporting.plot_adiabats", side_effect=OSError),
            self.assertRaises(OSError),
        ):
            run(data=self.data, out=self.output)
        self.assertEqual(list(self.output.iterdir()), [previous])
        self.assertEqual(previous.read_bytes(), b"previous")
        self.assertFalse(list(self.root.glob(".adiabat-*")))
