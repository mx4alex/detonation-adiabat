"""Молярные термодинамические функции по интервальным коэффициентам."""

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
    """Молярная масса в кг/моль и интервалы аппроксимации в К."""

    molar_mass: float
    _intervals: tuple[_TemperatureInterval, ...]

    @property
    def min_temperature(self) -> float:
        return self._intervals[0].min_temperature

    @property
    def max_temperature(self) -> float:
        return self._intervals[-1].max_temperature

    def evaluate(self, temperature: float, *, extend: bool = False) -> ThermodynamicProperties:
        """Вернуть cp, S°, H°(T) − H°(0), Φ° при заданной температуре в К.

        При extend=True за пределами таблицы теплоёмкость принимается постоянной.
        """
        if not isfinite(temperature) or temperature <= 0:
            raise ValueError("Нужна конечная положительная температура в К")
        clamped_temperature = min(max(temperature, self.min_temperature), self.max_temperature)
        if temperature != clamped_temperature and not extend:
            raise ValueError(
                "Допустимый диапазон температур "
                f"{self.min_temperature:g}–{self.max_temperature:g} К"
            )
        # На общей границе применяются коэффициенты нижнего интервала.
        interval = next(
            candidate
            for candidate in self._intervals
            if clamped_temperature <= candidate.max_temperature
        )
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
    property_columns = "gas Tmin_K Tmax_K M_g_mol A B C D E F G"
    metadata_columns = (
        "species_id H_atoms O_atoms N_atoms meta_1 meta_3 ref_1 ref_2 ref_3 ref_4 ref_12"
    )
    molar_masses: dict[str, float] = {}
    intervals_by_formula: dict[str, list[_TemperatureInterval]] = {}
    for row in read_table(path, property_columns, optional=metadata_columns):
        formula = row.text("gas")
        molar_mass = row.number("M_g_mol") / 1000
        previous_mass = molar_masses.setdefault(formula, molar_mass)
        if molar_mass <= 0 or previous_mass != molar_mass:
            raise ValueError("Для каждого вещества укажите одну положительную молярную массу")
        min_temperature, max_temperature = row.number("Tmin_K"), row.number("Tmax_K")
        if not 0 < min_temperature < max_temperature:
            raise ValueError("Неверные границы температурного интервала")
        coefficients = tuple(row.number(column) for column in "ABCDEFG")
        intervals_by_formula.setdefault(formula, []).append(
            _TemperatureInterval(min_temperature, max_temperature, coefficients)
        )

    return {
        formula: Species(molar_masses[formula], _ordered_intervals(intervals))
        for formula, intervals in intervals_by_formula.items()
    }


ReferencePoint: TypeAlias = tuple[str, float, float, float, float, float]


def load_reference_properties(path: str | Path) -> Iterator[ReferencePoint]:
    """Контрольные значения в порядке Cp, S, h и Φ для каждой пары газ – температура."""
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
