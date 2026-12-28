import io
import shutil
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from detonation_adiabat import DEFAULT_DATA, run
from detonation_adiabat.cli import main
from tests.csv_helpers import read_rows, write_rows


class CommandLineTests(unittest.TestCase):
    def setUp(self) -> None:
        temp_dir = TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.root = Path(temp_dir.name)
        self.output = self.root / "results"
        self.stdout = io.StringIO()
        self.stderr = io.StringIO()

    def invoke_cli(self, *args: str) -> int:
        with redirect_stdout(self.stdout), redirect_stderr(self.stderr):
            return main(["--out", str(self.output), *args])

    def test_default_data_and_summary(self) -> None:
        self.assertEqual(self.invoke_cli(), 0)
        self.assertEqual(self.stderr.getvalue(), "")
        summary = (self.output / "results.txt").read_text(encoding="utf-8")
        self.assertEqual(self.stdout.getvalue(), summary)
        self.assertIn("36 из 36", summary)
        self.assertIn("строка 19 из 49", summary)
        for name in ("pv.svg", "water.svg"):
            with self.subTest(file=name):
                svg_root = ElementTree.parse(self.output / name).getroot()
                self.assertEqual(svg_root.tag, "{http://www.w3.org/2000/svg}svg")
                self.assertTrue(svg_root.findall("{*}polyline"))

    def test_repeated_run_preserves_unrelated_files(self) -> None:
        run(out=self.output)
        original_files = {path.name: path.read_bytes() for path in self.output.iterdir()}
        note = self.output / "note.txt"
        note.write_text("Примечание", encoding="utf-8")
        data_dir = shutil.copytree(DEFAULT_DATA, self.root / "tables")
        self.assertEqual(self.invoke_cli("--data", str(data_dir)), 0)
        self.assertEqual(note.read_text(encoding="utf-8"), "Примечание")
        for name, contents in original_files.items():
            with self.subTest(file=name):
                self.assertEqual((self.output / name).read_bytes(), contents)

    def test_missing_last_input_does_not_replace_previous_results(self) -> None:
        data_dir = shutil.copytree(
            DEFAULT_DATA,
            self.root / "tables",
            ignore=shutil.ignore_patterns("equilibrium_states.csv"),
        )
        self.output.mkdir()
        previous_result = self.output / "nir.csv"
        previous_result.write_bytes(b"previous")
        self.assertEqual(self.invoke_cli("--data", str(data_dir)), 1)
        self.assertIn("equilibrium_states.csv", self.stderr.getvalue())
        self.assertNotIn("Traceback", self.stderr.getvalue())
        self.assertEqual(self.stdout.getvalue(), "")
        self.assertEqual(list(self.output.iterdir()), [previous_result])
        self.assertEqual(previous_result.read_bytes(), b"previous")
        self.assertFalse(list(self.root.glob(".adiabat-*")))

    def test_bad_number_in_csv_reports_location(self) -> None:
        data_dir = self.root / "tables"
        data_dir.mkdir()
        header, first_row = read_rows(DEFAULT_DATA / "gas_intervals.csv")[:2]
        first_row[header.index("M_g_mol")] = "NaN"
        write_rows(data_dir / "gas_intervals.csv", [header, first_row])
        self.assertEqual(self.invoke_cli("--data", str(data_dir)), 1)
        for expected in ("gas_intervals.csv", "строка 2", "M_g_mol"):
            self.assertIn(expected, self.stderr.getvalue())
        self.assertFalse(self.output.exists())

    def test_input_directory_is_not_an_output_directory(self) -> None:
        with self.assertRaisesRegex(ValueError, "отдельный каталог"):
            run(self.root, self.root)

    def test_output_conflict_is_detected_before_replacing_files(self) -> None:
        self.output.mkdir()
        previous_result = self.output / "nir.csv"
        previous_result.write_bytes(b"previous")
        (self.output / "pv.svg").mkdir()
        self.assertEqual(self.invoke_cli(), 1)
        self.assertIn("pv.svg", self.stderr.getvalue())
        self.assertEqual(previous_result.read_bytes(), b"previous")
        self.assertEqual({path.name for path in self.output.iterdir()}, {"nir.csv", "pv.svg"})
