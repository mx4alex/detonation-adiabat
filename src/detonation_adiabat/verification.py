"""Запуск проверок на комплекте исходных и контрольных таблиц."""

from pathlib import Path

from .checks import (
    VerificationResult,
    check_intervals,
    check_mixture,
    check_shomate,
    compare_water,
)
from .curves import load_mixture, read_states
from .reporting import write_report
from .shomate import load_gases, load_shomate_reference
from .thermo_data import load_reference_properties, load_species

DEFAULT_DATA = Path(__file__).resolve().with_name("data")


def verify(data: Path = DEFAULT_DATA) -> VerificationResult:
    """Выполнить все сверки и вернуть результаты без записи на диск."""
    species = load_species(data / "gas_intervals.csv")
    shomate = check_shomate(
        load_gases(data / "shomate.csv"),
        load_shomate_reference(data / "nir_control.csv"),
    )
    water = compare_water(shomate, species)
    intervals = check_intervals(species, load_reference_properties(data / "thermo_control.csv"))
    mixture = check_mixture(
        load_mixture(data / "mixture.csv", species),
        tuple(read_states(data / "frozen_states.csv")),
        tuple(read_states(data / "equilibrium_states.csv")),
        species,
    )
    return VerificationResult(shomate, water, intervals, mixture)


def run(data: Path = DEFAULT_DATA, out: Path = Path("results")) -> str:
    """Проверить таблицы, сохранить отчёт и вернуть текст сводки."""
    if out.resolve() in (data.resolve(), DEFAULT_DATA):
        raise ValueError("Выберите отдельный каталог для результатов")
    return write_report(verify(data), out)
