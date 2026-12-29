"""Молярные термодинамические функции по интервальным коэффициентам."""

from bisect import bisect_left
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise
from math import isfinite, log
from pathlib import Path
from typing import NamedTuple, TypeAlias

from .csv_tables import read_table


class ThermodynamicProperties(NamedTuple):
    """Cp, S и Φ в Дж/(моль·К), тепловая часть энтальпии в Дж/моль."""

    cp: float
    entropy: float
    enthalpy: float
    phi: float


@dataclass(frozen=True, slots=True)
class _TemperatureInterval:
    min_temperature: float
    max_temperature: float
    coefficients: tuple[float, ...]

    def evaluate(self, temperature: float) -> tuple[float, float, float]:
        # Коэффициенты A…G для безразмерной температуры x = T / (10⁴ К).
        a, b, c, d, e, f, g = self.coefficients
        x = temperature / 10_000
        cp = b + 2 * c / x**2 + x * (2 * e + x * (6 * f + x * 12 * g))
        entropy = a + b * (1 + log(x)) - c / x**2 + x * (2 * e + x * (3 * f + x * 4 * g))
        enthalpy = 10_000 * (-d - 2 * c / x + x * (b + x * (e + x * (2 * f + x * 3 * g))))
        return cp, entropy, enthalpy


@dataclass(frozen=True, slots=True)
class Species:
    """Масса в кг/моль, интервалы в К, числа атомов H, O, N и поправка к Q в Дж/моль."""

    molar_mass: float
    _intervals: tuple[_TemperatureInterval, ...]
    formula: str
    atoms: tuple[int, int, int]
    enthalpy_offset: float

    @property
    def min_temperature(self) -> float:
        return self._intervals[0].min_temperature

    @property
    def max_temperature(self) -> float:
        return self._intervals[-1].max_temperature

    def interval_number(self, temperature: float) -> int:
        """Номер набора с единицы. На стыке действует нижний интервал."""
        if not isfinite(temperature) or temperature <= 0:
            raise ValueError("Нужна конечная положительная температура в К")
        index = bisect_left(self._intervals, temperature, key=lambda span: span.max_temperature)
        return min(index + 1, len(self._intervals))

    def evaluate(self, temperature: float, *, extend: bool = False) -> ThermodynamicProperties:
        """Вернуть cp, S°, H°(T) − H°(0), Φ° при заданной температуре в К.

        При extend=True за пределами таблицы теплоёмкость принимается постоянной.
        """
        number = self.interval_number(temperature)
        clamped_temperature = min(max(temperature, self.min_temperature), self.max_temperature)
        if temperature != clamped_temperature and not extend:
            raise ValueError(
                "Допустимый диапазон температур "
                f"{self.min_temperature:g}–{self.max_temperature:g} К"
            )
        interval = self._intervals[number - 1]
        cp, entropy, enthalpy = interval.evaluate(clamped_temperature)
        if temperature != clamped_temperature:
            enthalpy += cp * (temperature - clamped_temperature)
            entropy += cp * log(temperature / clamped_temperature)
        return ThermodynamicProperties(cp, entropy, enthalpy, entropy - enthalpy / temperature)


def _ordered_intervals(intervals: list[_TemperatureInterval]) -> tuple[_TemperatureInterval, ...]:
    intervals.sort(key=lambda interval: interval.min_temperature)
    if any(lower.max_temperature != upper.min_temperature for lower, upper in pairwise(intervals)):
        raise ValueError("Обнаружен разрыв или перекрытие температурных интервалов")
    return tuple(intervals)


def load_species(path: str | Path) -> dict[str, Species]:
    """Проверить, что интервалы каждого вещества идут без разрывов и перекрытий."""
    property_columns = "gas Tmin_K Tmax_K M_g_mol A B C D E F G H_atoms O_atoms N_atoms ref_3 ref_4"
    metadata_columns = "species_id meta_1 meta_3 ref_1 ref_2 ref_12"
    constants: dict[str, tuple[float, tuple[int, int, int], float, float]] = {}
    intervals_by_formula: dict[str, list[_TemperatureInterval]] = {}
    for row in read_table(path, property_columns, optional=metadata_columns):
        formula = row.text("gas")
        molar_mass = row.number("M_g_mol") / 1000
        counts = row.number("H_atoms"), row.number("O_atoms"), row.number("N_atoms")
        if not any(counts) or any(x < 0 or not x.is_integer() for x in counts):
            raise ValueError(f"Недопустимый элементный состав {formula}")
        atoms = int(counts[0]), int(counts[1]), int(counts[2])
        values = molar_mass, atoms, row.number("ref_3"), row.number("ref_4")
        if molar_mass <= 0 or constants.setdefault(formula, values) != values:
            raise ValueError(f"Проверьте массу, состав и опорные значения {formula}")
        min_temperature, max_temperature = row.number("Tmin_K"), row.number("Tmax_K")
        if not 0 < min_temperature < max_temperature:
            raise ValueError("Неверные границы температурного интервала")
        coefficients = tuple(row.number(column) for column in "ABCDEFG")
        intervals_by_formula.setdefault(formula, []).append(
            _TemperatureInterval(min_temperature, max_temperature, coefficients)
        )

    species = {}
    for formula, intervals in intervals_by_formula.items():
        mass, atoms, formation, thermal_reference = constants[formula]
        # ref_3 = ΔfH°(298,15 К), ref_4 = H°(298,15 К) − H°(0) в кДж/моль.
        offset = 1000 * (formation - thermal_reference)
        species[formula] = Species(mass, _ordered_intervals(intervals), formula, atoms, offset)
    return species


ReferencePoint: TypeAlias = tuple[str, float, float, float, float, float]


def load_reference_properties(path: str | Path) -> Iterator[ReferencePoint]:
    """Контрольные значения в порядке Cp, S°, Q и Φ° для каждой пары газ – температура."""
    property_columns = "Cp_J_molK S_J_molK h_J_mol Phi_J_molK"
    seen: set[tuple[str, float]] = set()
    for row in read_table(path, "gas T_K " + property_columns):
        formula, temperature = row.text("gas"), row.number("T_K")
        if temperature <= 0 or (formula, temperature) in seen:
            raise ValueError("Недопустимая температура или повтор контрольной точки")
        seen.add((formula, temperature))
        yield (
            formula,
            temperature,
            row.number("Cp_J_molK"),
            row.number("S_J_molK"),
            row.number("h_J_mol"),
            row.number("Phi_J_molK"),
        )
