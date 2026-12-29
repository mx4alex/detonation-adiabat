"""Удельные свойства смеси идеальных газов при известном составе."""

from collections.abc import Mapping
from dataclasses import dataclass
from math import fsum, isfinite, log

from .thermo_data import Species

MOLAR_GAS_CONSTANT = 8.3144  # Дж/(моль·К), значение из контрольного примера
STANDARD_PRESSURE = 101_325.0  # Па
Components = tuple[tuple[Species, float], ...]


@dataclass(frozen=True, slots=True)
class MixtureProperties:
    """h в Дж/кг, s и cp в Дж/(кг·К), химические потенциалы в Дж/моль."""

    enthalpy: float
    entropy: float
    frozen_cp: float
    chemical_potentials: Mapping[str, float]


@dataclass(frozen=True, slots=True)
class IdealGasMixture:
    """Количества присутствующих в смеси веществ заданы в моль/кг."""

    components: Components

    def __post_init__(self) -> None:
        if not self.components or any(not isfinite(n) or n <= 0 for _, n in self.components):
            raise ValueError("Требуются положительные количества компонентов")
        mass = fsum(gas.molar_mass * n for gas, n in self.components)
        if abs(mass - 1) > 1e-9:
            raise ValueError("Сумма массовых долей отличается от единицы")

    @property
    def specific_gas_constant(self) -> float:
        return MOLAR_GAS_CONSTANT * sum(n for _, n in self.components)

    @property
    def atom_totals(self) -> tuple[float, ...]:
        """Количество атомов H, O и N в молях на килограмм смеси."""
        return tuple(fsum(n * gas.atoms[i] for gas, n in self.components) for i in range(3))

    def specific_volume(self, pressure: float, temperature: float) -> float:
        if not isfinite(pressure) or pressure <= 0 or not isfinite(temperature) or temperature <= 0:
            raise ValueError("Давление и температура должны быть конечными и положительными")
        return self.specific_gas_constant * temperature / pressure

    def thermal_enthalpy(self, temperature: float) -> float:
        """Тепловая часть в Дж/кг. Разности допустимы при неизменном составе."""
        return sum(n * gas.evaluate(temperature).enthalpy for gas, n in self.components)

    def properties(self, pressure: float, temperature: float) -> MixtureProperties:
        if not isfinite(pressure) or pressure <= 0:
            raise ValueError("Требуется конечное положительное давление")
        total = fsum(n for _, n in self.components)
        enthalpy = entropy = frozen_cp = 0.0
        potentials = {}
        for gas, moles_per_kg in self.components:
            values = gas.evaluate(temperature)
            partial_pressure = pressure * (moles_per_kg / total)
            molar_entropy = values.entropy - MOLAR_GAS_CONSTANT * log(
                partial_pressure / STANDARD_PRESSURE
            )
            molar_enthalpy = values.enthalpy + gas.enthalpy_offset
            potentials[gas.formula] = molar_enthalpy - temperature * molar_entropy
            enthalpy += moles_per_kg * molar_enthalpy
            entropy += moles_per_kg * molar_entropy
            frozen_cp += moles_per_kg * values.cp
        return MixtureProperties(enthalpy, entropy, frozen_cp, potentials)

    def equilibrium_residual(self, potentials: Mapping[str, float]) -> float:
        """Наибольшая невязка условий равновесия для базиса H, O и N₂, Дж/моль."""
        basis = potentials["H"], potentials["O"], potentials["N2"] / 2
        return max(
            abs(
                potentials[gas.formula]
                - fsum(a * mu for a, mu in zip(gas.atoms, basis, strict=True))
            )
            for gas, _ in self.components
            if gas.formula not in {"H", "O", "N2"}
        )
