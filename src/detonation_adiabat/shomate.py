"""Свойства газов по уравнению Шомейта."""

from collections.abc import Iterator
from dataclasses import dataclass
from math import log
from pathlib import Path
from typing import NamedTuple

from .csv_tables import read_table


class GasProperties(NamedTuple):
    """Молярные теплоёмкость и энтропия в Дж/(моль·К), тепловая часть энтальпии в Дж/моль."""

    cp: float
    entropy: float
    enthalpy: float


@dataclass(frozen=True, slots=True)
class ShomateGas:
    """Коэффициенты одного газа, температурные границы и опорные значения."""

    min_temperature: float
    max_temperature: float
    reference_temperature: float
    reference_enthalpy: float
    reference_entropy: float
    a: float
    b: float
    c: float
    d: float
    e: float

    def evaluate(self, temperature: float) -> GasProperties:
        """Вычислить свойства при заданной температуре в кельвинах без экстраполяции."""
        if not self.min_temperature <= temperature <= self.max_temperature:
            raise ValueError("Температура вне интервала аппроксимации")
        x = temperature / 1000
        x_ref = self.reference_temperature / 1000
        a, b, c, d, e = self.a, self.b, self.c, self.d, self.e
        cp = a + b * x + c / x**2 + d * x**2 + e * x**3
        enthalpy = self.reference_enthalpy + 1000 * (
            a * (x - x_ref)
            + b * (x * x - x_ref * x_ref) / 2
            - c * (1 / x - 1 / x_ref)
            + d * (x**3 - x_ref**3) / 3
            + e * (x**4 - x_ref**4) / 4
        )
        entropy = (
            self.reference_entropy
            + a * log(x / x_ref)
            + b * (x - x_ref)
            - c * (1 / x**2 - 1 / x_ref**2) / 2
        )
        entropy += d * (x * x - x_ref * x_ref) / 2 + e * (x**3 - x_ref**3) / 3
        return GasProperties(cp, entropy, enthalpy)


def load_gases(path: Path) -> dict[str, ShomateGas]:
    """Для каждого газа таблица содержит один набор коэффициентов Шомейта."""
    gases: dict[str, ShomateGas] = {}
    numeric_columns = "Tmin_K Tmax_K Tref_K href_J_mol Sref_J_molK a b c d e"
    for row in read_table(path, "gas phase " + numeric_columns):
        formula = row.text("gas")
        if formula in gases or row.text("phase") != "g":
            raise ValueError("Повтор вещества или неверная фаза в таблице Шомейта")
        gas = ShomateGas(
            min_temperature=row.number("Tmin_K"),
            max_temperature=row.number("Tmax_K"),
            reference_temperature=row.number("Tref_K"),
            reference_enthalpy=row.number("href_J_mol"),
            reference_entropy=row.number("Sref_J_molK"),
            a=row.number("a"),
            b=row.number("b"),
            c=row.number("c"),
            d=row.number("d"),
            e=row.number("e"),
        )
        if not (
            0 < gas.min_temperature < gas.max_temperature
            and gas.min_temperature <= gas.reference_temperature <= gas.max_temperature
        ):
            raise ValueError("Некорректные температурные границы или опорная температура")
        gases[formula] = gas
    return gases


class ShomateReference(NamedTuple):
    formula: str
    temperature: float
    control: GasProperties
    tabulated: GasProperties

    @property
    def tabulated_cp(self) -> float:
        return self.tabulated.cp


def load_shomate_reference(path: Path) -> Iterator[ShomateReference]:
    """Прочитать контрольные и справочные значения Cp, S° и Q."""
    columns = (
        "gas T_K Cp_calc_J_molK Cp_tab_J_molK h_calc_J_mol h_tab_J_mol "
        "S_calc_J_molK S_tab_J_molK dCp_J_molK dh_J_mol dS_J_molK"
    )
    for row in read_table(path, columns):
        reference = ShomateReference(
            formula=row.text("gas"),
            temperature=row.number("T_K"),
            control=GasProperties(
                cp=row.number("Cp_calc_J_molK"),
                entropy=row.number("S_calc_J_molK"),
                enthalpy=row.number("h_calc_J_mol"),
            ),
            tabulated=GasProperties(
                cp=row.number("Cp_tab_J_molK"),
                entropy=row.number("S_tab_J_molK"),
                enthalpy=row.number("h_tab_J_mol"),
            ),
        )
        differences = row.number("dCp_J_molK"), row.number("dS_J_molK"), row.number("dh_J_mol")
        for control, tabulated, delta in zip(
            reference.control, reference.tabulated, differences, strict=True
        ):
            if abs(control - tabulated - delta) > 1e-8:
                raise ArithmeticError(
                    f"Проверьте данные {reference.formula} при {reference.temperature:g} К"
                )
        yield reference
