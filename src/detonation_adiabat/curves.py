"""Расчёт ударной адиабаты при постоянном составе и чтение контрольных таблиц."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import isfinite, sqrt
from pathlib import Path
from typing import NamedTuple

from .csv_tables import TableRow, read_table
from .mixture import IdealGasMixture
from .thermo_data import Species

_STATE_GASES = ("H2", "OH", "H2O", "O2", "H2O2", "HO2", "N2", "H", "O")


class WaveState(NamedTuple):
    pressure: float
    temperature: float
    specific_volume: float


@dataclass(frozen=True, slots=True)
class MichelsonLine:
    initial_pressure: float
    initial_volume: float
    wave_speed: float

    def pressure_at(self, specific_volume: float) -> float:
        mass_flux = self.wave_speed / self.initial_volume
        return self.initial_pressure + mass_flux**2 * (self.initial_volume - specific_volume)


@dataclass(frozen=True, slots=True)
class TabulatedState:
    """Состояние смеси в единицах СИ.

    Удельный объём дан в м³/кг, плотность в кг/м³, давление в Па,
    температура в К, скорости в м/с.
    """

    specific_volume: float
    flow_speed: float
    pressure: float
    temperature: float
    density: float
    equilibrium_sound_speed: float
    wave_speed: float
    enthalpy: float
    entropy: float
    amounts: tuple[tuple[str, float], ...]

    @property
    def speed_residual(self) -> float:
        return self.wave_speed - self.flow_speed - self.equilibrium_sound_speed


def _parse_state(row: TableRow) -> TabulatedState:
    specific_volume = row.number("v_m3_kg")
    density = row.number("rho_kg_m3")
    pressure = row.number("p_Pa")
    temperature = row.number("T_K")
    if (
        min(specific_volume, pressure, temperature, density) <= 0
        or abs(density * specific_volume - 1) > 1e-9
    ):
        raise ValueError("Проверьте температуру, давление, удельный объём и плотность")
    amounts = tuple((name, row.number(f"{name}_mol_kg")) for name in _STATE_GASES)
    if any(n < 0 for _, n in amounts):
        raise ValueError("Отрицательное количество вещества в таблице состояний")
    if min(row.number("D_m_s") - row.number("u_m_s"), row.number("a_eq_m_s")) <= 0:
        raise ValueError("Проверьте скорость относительно фронта и скорость звука")
    return TabulatedState(
        specific_volume=specific_volume,
        flow_speed=row.number("u_m_s"),
        pressure=pressure,
        temperature=temperature,
        density=density,
        equilibrium_sound_speed=row.number("a_eq_m_s"),
        wave_speed=row.number("D_m_s"),
        enthalpy=row.number("h_J_kg"),
        entropy=row.number("s_J_kgK"),
        amounts=amounts,
    )


def read_states(path: Path) -> list[TabulatedState]:
    """Прочитать состояния. Давление в исходной таблице должно строго возрастать."""
    columns = (
        "v_m3_kg u_m_s p_Pa T_K rho_kg_m3 a_eq_m_s a_frozen_m_s D_m_s "
        "M_kg_mol h_J_kg s_J_kgK gamma_eq gamma_frozen "
        "u_plus_a_eq_m_s u_plus_a_frozen_m_s "
    ) + " ".join(f"{formula}_mol_kg" for formula in _STATE_GASES)
    states: list[TabulatedState] = []
    for row in read_table(path, columns):
        state = _parse_state(row)
        if states and state.pressure <= states[-1].pressure:
            raise ValueError("Давления должны возрастать")
        states.append(state)
    return states


def find_chapman_jouguet_index(states: Sequence[TabulatedState]) -> int:
    """Вернуть индекс точки Чепмена – Жуге в таблице равновесных состояний (с нуля)."""
    if len(states) < 3:
        raise ValueError("Для проверки нужны точка и два соседних состояния")
    index = min(range(len(states)), key=lambda row: abs(states[row].speed_residual))
    if index == 0 or index == len(states) - 1:
        raise ArithmeticError("У контрольной точки нет двух соседних состояний")

    point = states[index]
    if not (
        all(row.speed_residual > 0 for row in states[:index])
        and all(row.speed_residual < 0 for row in states[index + 1 :])
        and point.wave_speed == min(state.wave_speed for state in states)
        and abs(point.speed_residual) < 1e-5
    ):
        raise ArithmeticError("Не подтверждена контрольная точка равновесной таблицы")
    return index


@dataclass(frozen=True, slots=True)
class FrozenMixture(IdealGasMixture):
    initial_flow_speed: float
    initial_pressure: float
    initial_temperature: float
    max_pressure: float

    @property
    def initial_volume(self) -> float:
        return self.specific_volume(self.initial_pressure, self.initial_temperature)

    def michelson_line(self, wave_speed: float) -> MichelsonLine:
        return MichelsonLine(self.initial_pressure, self.initial_volume, wave_speed)

    def wave_speed(self, pressure: float, volume: float) -> float:
        if pressure <= self.initial_pressure or not 0 < volume < self.initial_volume:
            raise ValueError("Для определения скорости требуется состояние на ветви сжатия")
        return self.initial_volume * sqrt(
            (pressure - self.initial_pressure) / (self.initial_volume - volume)
        )

    def front_at_speed(self, wave_speed: float, low: float, high: float) -> WaveState:
        """Найти ненулевое сжатие на прямой Михельсона в пределах контрольной сетки."""
        line = self.michelson_line(wave_speed)
        if not isfinite(wave_speed) or wave_speed <= 0:
            raise ValueError("Требуется конечная положительная скорость волны")
        # Границы строго выше p₀, чтобы не выбрать исходное состояние.
        if not self.initial_pressure < low < high:
            raise ValueError("Недостаточный диапазон давлений")
        _, low_volume = self.solve_at_pressure(low)
        _, high_volume = self.solve_at_pressure(high)
        if line.pressure_at(low_volume) < low or line.pressure_at(high_volume) > high:
            raise ValueError("Скорость волны не соответствует выбранному диапазону давлений")
        for _ in range(80):
            pressure = (low + high) / 2
            temperature, volume = self.solve_at_pressure(pressure)
            residual = pressure - line.pressure_at(volume)
            if abs(residual) < 1e-5:
                return WaveState(pressure, temperature, volume)
            if residual < 0:
                low = pressure
            else:
                high = pressure
        raise ArithmeticError("Не найдено пересечение ударной адиабаты с прямой Михельсона")

    def energy_residual(self, pressure: float, temperature: float) -> float:
        final_volume = self.specific_volume(pressure, temperature)
        pressure_change = pressure - self.initial_pressure
        compression_work = 0.5 * pressure_change * (self.initial_volume + final_volume)
        enthalpy_change = self.thermal_enthalpy(temperature) - self.thermal_enthalpy(
            self.initial_temperature
        )
        return enthalpy_change - compression_work

    def solve_at_pressure(self, pressure: float) -> tuple[float, float]:
        """Найти температуру и удельный объём при заданном давлении методом бисекции."""
        if not isfinite(pressure) or pressure <= self.initial_pressure:
            raise ValueError("Для сжатия требуется давление выше начального")
        lower_temperature = self.initial_temperature
        upper_temperature = min(gas.max_temperature for gas, _ in self.components)
        if (
            self.energy_residual(pressure, lower_temperature) > 0
            or self.energy_residual(pressure, upper_temperature) < 0
        ):
            raise ValueError("Не удалось подтвердить наличие корня в заданном диапазоне температур")
        for _ in range(80):
            temperature = (lower_temperature + upper_temperature) / 2
            residual = self.energy_residual(pressure, temperature)
            if abs(residual) < 1e-6:
                return temperature, self.specific_volume(pressure, temperature)
            if residual < 0:
                lower_temperature = temperature
            else:
                upper_temperature = temperature
        raise ArithmeticError("Не удалось достичь заданной точности решения уравнения энергии")


def _normalize_components(
    amounts_mol: Mapping[str, float], species: Mapping[str, Species]
) -> tuple[tuple[Species, float], ...]:
    if amounts_mol.keys() != species.keys() or not any(amounts_mol.values()):
        raise ValueError(
            "В mixture.csv укажите все газы и хотя бы одно положительное количество вещества"
        )
    active_components = [
        (gas, amounts_mol[formula]) for formula, gas in species.items() if amounts_mol[formula] > 0
    ]
    mixture_mass_kg = sum(gas.molar_mass * amount_mol for gas, amount_mol in active_components)
    return tuple((gas, amount / mixture_mass_kg) for gas, amount in active_components)


def load_mixture(path: Path, species: Mapping[str, Species]) -> FrozenMixture:
    """Связать состав с таблицей свойств по формуле газа, независимо от порядка строк."""
    condition_columns = ("u0_m_s", "p0_Pa", "T0_K", "p_max_Pa")
    initial_conditions: tuple[float, ...] | None = None
    amounts_mol: dict[str, float] = {}
    for row in read_table(path, "gas amount_mol " + " ".join(condition_columns)):
        formula, amount_mol = row.text("gas"), row.number("amount_mol")
        if formula not in species or formula in amounts_mol or amount_mol < 0:
            raise ValueError("В составе есть неизвестный газ, повтор или отрицательное количество")
        row_conditions = tuple(row.number(column) for column in condition_columns)
        if initial_conditions is not None and row_conditions != initial_conditions:
            raise ValueError("Строки состава задают разные начальные условия")
        initial_conditions = row_conditions
        amounts_mol[formula] = amount_mol
    if initial_conditions is None:
        raise ValueError("Не заданы начальные условия смеси")
    initial_flow_speed, initial_pressure, initial_temperature, max_pressure = initial_conditions
    if not (max_pressure > initial_pressure > 0 and initial_temperature > 0):
        raise ValueError("Некорректное начальное состояние")
    if initial_flow_speed != 0:
        raise ValueError("Для контрольного примера смесь перед волной должна покоиться")
    return FrozenMixture(
        initial_flow_speed=initial_flow_speed,
        initial_pressure=initial_pressure,
        initial_temperature=initial_temperature,
        max_pressure=max_pressure,
        components=_normalize_components(amounts_mol, species),
    )
