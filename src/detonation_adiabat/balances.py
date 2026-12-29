"""Проверки табличных состояний по составу, температуре и давлению."""

from collections.abc import Mapping, Sequence
from math import isfinite
from typing import NamedTuple

from .curves import FrozenMixture, TabulatedState
from .mixture import IdealGasMixture
from .thermo_data import Species


class StateCheck(NamedTuple):
    pressure: float
    enthalpy: float
    entropy: float
    frozen_cp: float
    volume_error: float
    enthalpy_error: float
    entropy_error: float
    atom_error: float
    speed_residual: float
    momentum_residual: float
    energy_residual: float
    equilibrium_residual: float | None


def _check(error: float, limit: float, quantity: str) -> None:
    if not isfinite(error) or abs(error) > limit:
        raise ArithmeticError(f"Невязка для величины «{quantity}» превышает допуск {limit:g}")


def _check_state(
    initial: FrozenMixture,
    initial_enthalpy: float,
    state: TabulatedState,
    species: Mapping[str, Species] | None,
) -> StateCheck:
    pressure, volume = state.pressure, state.specific_volume
    if pressure <= initial.initial_pressure or volume >= initial.initial_volume:
        raise ValueError("Состояние вне ветви сжатия")
    composition: IdealGasMixture
    if species is None:
        composition = initial
        expected = {gas.formula: n for gas, n in initial.components}
        for name, amount in state.amounts:
            _check(amount - expected.get(name, 0), 1e-8, f"исходный состав, {name}")
    else:
        if any(name not in species or amount <= 0 for name, amount in state.amounts):
            raise ValueError("Для проверки равновесия нужны все девять компонентов")
        composition = IdealGasMixture(tuple((species[name], n) for name, n in state.amounts))

    props = composition.properties(pressure, state.temperature)
    atom_error = max(
        abs(a - b) for a, b in zip(initial.atom_totals, composition.atom_totals, strict=True)
    )
    line = initial.michelson_line(state.wave_speed)
    equilibrium_error = None
    if species is not None:
        equilibrium_error = composition.equilibrium_residual(props.chemical_potentials)
        _check(equilibrium_error, 1e-3, "химическое равновесие")

    result = StateCheck(
        pressure,
        props.enthalpy,
        props.entropy,
        props.frozen_cp,
        composition.specific_volume(pressure, state.temperature) - volume,
        props.enthalpy - state.enthalpy,
        props.entropy - state.entropy,
        atom_error,
        state.wave_speed - state.flow_speed - state.wave_speed * volume / initial.initial_volume,
        pressure - line.pressure_at(volume),
        props.enthalpy
        - initial_enthalpy
        - 0.5 * (pressure - initial.initial_pressure) * (volume + initial.initial_volume),
        equilibrium_error,
    )
    # Абсолютные допуски для округлённых исходных таблиц, в единицах СИ.
    _check(result.volume_error, 1e-10, "удельный объём")
    _check(result.enthalpy_error, 1e-4, "удельная энтальпия")
    _check(result.entropy_error, 1e-6, "удельная энтропия")
    _check(result.atom_error, 1e-8, "баланс элементов")
    _check(result.speed_residual, 1e-7, "скорость относительно фронта")
    _check(result.momentum_residual, 1e-3, "давление на прямой Михельсона")
    _check(result.energy_residual, 1e-3, "уравнение Гюгонио")
    return result


def check_states(
    initial: FrozenMixture,
    states: Sequence[TabulatedState],
    *,
    product_species: Mapping[str, Species] | None = None,
) -> tuple[StateCheck, ...]:
    """При заданном составе продуктов проверить также условия равновесия."""
    initial_enthalpy = initial.properties(
        initial.initial_pressure, initial.initial_temperature
    ).enthalpy
    checks = []
    for number, state in enumerate(states, 1):
        try:
            checks.append(_check_state(initial, initial_enthalpy, state, product_species))
        except (ArithmeticError, ValueError) as error:
            label = "продукты" if product_species is not None else "постоянный состав"
            raise type(error)(f"{label}, точка {number}: {error}") from error
    return tuple(checks)
