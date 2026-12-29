"""Сверка с контрольными значениями без чтения и записи файлов."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import floor, log10, ulp
from typing import Literal, NamedTuple

from .balances import StateCheck, check_states
from .curves import (
    FrozenMixture,
    MichelsonLine,
    TabulatedState,
    WaveState,
    find_chapman_jouguet_index,
)
from .shomate import GasProperties, ShomateGas, ShomateReference
from .thermo_data import ReferencePoint, Species, ThermodynamicProperties

_SHOMATE_POINTS = frozenset(
    (formula, float(temperature))
    for formula in ("H2O", "CO2")
    for temperature in range(400, 1401, 200)
)
SHOMATE_VALUE_COUNT = len(_SHOMATE_POINTS) * len(GasProperties._fields)
_TEMPERATURES_PER_SPECIES = 203
_SPECIES_COUNT = 9
_FROZEN_COUNT = 102
_EQUILIBRIUM_COUNT = 49


class ShomateComparison(NamedTuple):
    reference: ShomateReference
    calculated: GasProperties

    @property
    def tabulated_errors(self) -> GasProperties:
        return GasProperties(
            *(
                value - target
                for value, target in zip(self.calculated, self.reference.tabulated, strict=True)
            )
        )


class WaterComparison(NamedTuple):
    temperature: float
    tabulated_cp: float
    shomate_cp: float
    interval_cp: float
    shomate_error: float
    interval_error: float


def _check_rounding(calculated: GasProperties, reference: ShomateReference) -> None:
    control = reference.control
    for value, expected, decimals in (
        (calculated.cp, control.cp, 3),
        (calculated.enthalpy, control.enthalpy, 2),
        (calculated.entropy, control.entropy, 3),
    ):
        if round(value, decimals) != round(expected, decimals):
            raise ArithmeticError(
                f"Расхождение с nir_control.csv для {reference.formula} "
                f"при {reference.temperature} К"
            )


def check_shomate(
    gases: Mapping[str, ShomateGas], references: Iterable[ShomateReference]
) -> tuple[ShomateComparison, ...]:
    checked: set[tuple[str, float]] = set()
    comparisons = []
    for reference in references:
        point = reference.formula, reference.temperature
        if reference.formula not in gases or point in checked:
            raise ValueError("Неизвестный газ или повторная контрольная точка")
        checked.add(point)
        calculated = gases[reference.formula].evaluate(reference.temperature)
        _check_rounding(calculated, reference)
        comparisons.append(ShomateComparison(reference, calculated))
    if checked != _SHOMATE_POINTS:
        raise ValueError("Набор контрольных точек в nir_control.csv не совпадает с ожидаемым")
    return tuple(comparisons)


def compare_water(
    comparisons: Iterable[ShomateComparison], species: Mapping[str, Species]
) -> tuple[WaterComparison, ...]:
    water = species.get("H2O")
    if water is None:
        raise ValueError("Отсутствуют интервальные коэффициенты для H₂O")
    rows = []
    for reference, calculated in comparisons:
        if reference.formula != "H2O":
            continue
        temperature = reference.temperature
        tabulated_cp = reference.tabulated_cp
        interval_cp = water.evaluate(temperature).cp
        rows.append(
            WaterComparison(
                temperature,
                tabulated_cp,
                calculated.cp,
                interval_cp,
                calculated.cp - tabulated_cp,
                interval_cp - tabulated_cp,
            )
        )
    return tuple(sorted(rows))


TemperatureRegion = Literal["below", "inside", "above"]


class IntervalComparison(NamedTuple):
    formula: str
    temperature: float
    region: TemperatureRegion
    interval_number: int
    calculated: ThermodynamicProperties
    reference: ThermodynamicProperties
    errors: ThermodynamicProperties


def _region(gas: Species, temperature: float) -> TemperatureRegion:
    if temperature < gas.min_temperature:
        return "below"
    if temperature > gas.max_temperature:
        return "above"
    return "inside"


def _rounding_tolerance(target: float) -> float:
    """Допуск для девяти значащих цифр с учётом ошибок представления float."""
    half_step = 0.5 * 10 ** (floor(log10(abs(target))) - 8) if target else 0
    return half_step + 2 * ulp(target)


def _compare_interval(
    gas: Species, formula: str, temperature: float, reference: ThermodynamicProperties
) -> IntervalComparison:
    region = _region(gas, temperature)
    calculated = gas.evaluate(temperature, extend=region != "inside")
    errors = []
    for value, target in zip(calculated, reference, strict=True):
        error = value - target
        if abs(error) > _rounding_tolerance(target):
            raise ArithmeticError(f"Расхождение с таблицей для {formula} при {temperature} К")
        errors.append(error)
    return IntervalComparison(
        formula,
        temperature,
        region,
        gas.interval_number(temperature),
        calculated,
        reference,
        ThermodynamicProperties(*errors),
    )


def check_intervals(
    species: Mapping[str, Species], references: Iterable[ReferencePoint]
) -> tuple[IntervalComparison, ...]:
    counts: Counter[str] = Counter()
    comparisons = []
    for formula, temperature, *values in references:
        if formula not in species:
            raise ValueError("Для контрольного компонента нет интервалов аппроксимации")
        reference = ThermodynamicProperties(*values)
        comparisons.append(_compare_interval(species[formula], formula, temperature, reference))
        counts[formula] += 1
    expected_counts = {formula: _TEMPERATURES_PER_SPECIES for formula in species}
    if len(species) != _SPECIES_COUNT or counts != expected_counts:
        raise ValueError("Неверное число веществ или контрольных точек в thermo_control.csv")
    return tuple(comparisons)


class FrozenComparison(NamedTuple):
    pressure: float
    temperature: float
    reference_temperature: float
    temperature_error: float
    specific_volume: float
    reference_volume: float
    volume_error: float
    energy_residual: float


class IsobaricComparison(NamedTuple):
    pressure: float
    frozen_temperature: float
    product_temperature: float
    temperature_difference: float
    frozen_volume: float
    product_volume: float
    volume_difference: float
    frozen_speed: float
    product_speed: float


def compare_at_common_pressures(
    mixture: FrozenMixture,
    frozen: tuple[FrozenComparison, ...],
    equilibrium: tuple[TabulatedState, ...],
) -> tuple[IsobaricComparison, ...]:
    by_pressure = {row.pressure: row for row in frozen}
    pairs = []
    for state in equilibrium:
        row = by_pressure.get(state.pressure)
        if row is not None:
            pairs.append(
                IsobaricComparison(
                    row.pressure,
                    row.temperature,
                    state.temperature,
                    state.temperature - row.temperature,
                    row.specific_volume,
                    state.specific_volume,
                    state.specific_volume - row.specific_volume,
                    mixture.wave_speed(row.pressure, row.specific_volume),
                    state.wave_speed,
                )
            )
    return tuple(pairs)


@dataclass(frozen=True, slots=True)
class MixtureCheck:
    frozen: tuple[FrozenComparison, ...]
    equilibrium: tuple[TabulatedState, ...]
    cj_index: int
    max_temperature_error: float
    max_volume_error: float
    cj_line: MichelsonLine
    initial: WaveState
    front: WaveState
    frozen_checks: tuple[StateCheck, ...]
    product_checks: tuple[StateCheck, ...]
    common_pressures: tuple[IsobaricComparison, ...]

    @property
    def cj_state(self) -> TabulatedState:
        return self.equilibrium[self.cj_index]


def _compare_frozen(mixture: FrozenMixture, state: TabulatedState) -> FrozenComparison:
    temperature, volume = mixture.solve_at_pressure(state.pressure)
    return FrozenComparison(
        state.pressure,
        temperature,
        state.temperature,
        temperature - state.temperature,
        volume,
        state.specific_volume,
        volume - state.specific_volume,
        mixture.energy_residual(state.pressure, temperature),
    )


def check_mixture(
    mixture: FrozenMixture,
    frozen: tuple[TabulatedState, ...],
    equilibrium: tuple[TabulatedState, ...],
    species: Mapping[str, Species],
) -> MixtureCheck:
    if len(frozen) != _FROZEN_COUNT or len(equilibrium) != _EQUILIBRIUM_COUNT:
        raise ValueError(
            f"Ожидаемое число строк данных в frozen_states.csv — {_FROZEN_COUNT}, "
            f"в equilibrium_states.csv — {_EQUILIBRIUM_COUNT}"
        )
    comparisons = tuple(_compare_frozen(mixture, state) for state in frozen)
    max_temperature_error = max(abs(row.temperature_error) for row in comparisons)
    max_volume_error = max(abs(row.volume_error) for row in comparisons)
    if max_temperature_error > 1e-7 or max_volume_error > 1e-10:
        raise ArithmeticError("Расхождение с контрольной ударной адиабатой")
    frozen_checks = check_states(mixture, frozen)
    product_checks = check_states(mixture, equilibrium, product_species=species)
    cj_index = find_chapman_jouguet_index(equilibrium)
    common = compare_at_common_pressures(mixture, comparisons, equilibrium)
    if len(common) != 48:
        raise ValueError("Для контрольных таблиц ожидается 48 общих значений давления")
    return MixtureCheck(
        frozen=comparisons,
        equilibrium=equilibrium,
        cj_index=cj_index,
        max_temperature_error=max_temperature_error,
        max_volume_error=max_volume_error,
        cj_line=mixture.michelson_line(equilibrium[cj_index].wave_speed),
        initial=WaveState(
            mixture.initial_pressure, mixture.initial_temperature, mixture.initial_volume
        ),
        front=mixture.front_at_speed(
            equilibrium[cj_index].wave_speed, frozen[0].pressure, frozen[-1].pressure
        ),
        frozen_checks=frozen_checks,
        product_checks=product_checks,
        common_pressures=common,
    )


@dataclass(frozen=True, slots=True)
class VerificationResult:
    shomate: tuple[ShomateComparison, ...]
    water: tuple[WaterComparison, ...]
    intervals: tuple[IntervalComparison, ...]
    mixture: MixtureCheck
