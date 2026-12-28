"""Графики контрольного примера в SVG с фиксированными масштабами осей."""

from collections.abc import Iterable, Sequence
from html import escape
from pathlib import Path

from .curves import TabulatedState

BLUE = "#124b72"
RED = "#983919"
INK = "#15191d"
GRID = "#d5dadd"


class _SvgFigure:
    def __init__(self, height: int) -> None:
        self._elements = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="{height}" '
            f'viewBox="0 0 1000 {height}">',
            '<rect width="100%" height="100%" fill="white"/>',
        ]

    def label(
        self,
        x: float,
        y: float,
        value: str,
        anchor: str = "middle",
        color: str = INK,
        font_size: int = 34,
    ) -> None:
        self._elements.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" '
            f'font-family="Times New Roman, Liberation Serif, serif" '
            f'font-size="{font_size}" fill="{color}">{escape(value)}</text>'
        )

    def line(
        self,
        points: Iterable[tuple[float, float]],
        color: str = INK,
        width: int = 2,
        *,
        dashed: bool = False,
    ) -> None:
        coordinates = " ".join(f"{x:.3f},{y:.3f}" for x, y in points)
        dash_attribute = ' stroke-dasharray="14 8"' if dashed else ""
        self._elements.append(
            f'<polyline points="{coordinates}" fill="none" stroke="{color}" '
            f'stroke-width="{width}"{dash_attribute}/>'
        )

    def dot(self, x: float, y: float, color: str, radius: int = 9) -> None:
        self._elements.append(
            f'<circle cx="{x}" cy="{y}" r="{radius}" fill="{color}" '
            'stroke="white" stroke-width="2"/>'
        )

    def bar(self, x: float, y: float, width: float, height: float, color: str) -> None:
        self._elements.append(
            f'<rect x="{x}" y="{y}" width="{width}" height="{height}" fill="{color}"/>'
        )

    def save(self, path: Path) -> None:
        path.write_text("\n".join([*self._elements, "</svg>"]), encoding="utf-8")


def _format_tick(value: float, places: int) -> str:
    if value == 0:
        return "0"
    return f"{value:.{places}f}".replace(".", ",").replace("-", "−")


def _error_y(error: float) -> float:
    return 181 - 2190 * error


def _draw_error_axes(figure: _SvgFigure) -> None:
    figure.label(15, 35, "Отклонение теплоёмкости, Дж/(моль·К)", "start")
    for tick in (-0.12, -0.08, -0.04, 0, 0.04):
        tick_y = _error_y(tick)
        figure.line([(115, tick_y), (958, tick_y)], INK if tick == 0 else GRID)
        figure.label(104, tick_y + 10, _format_tick(tick, 2), "end")
    figure.line([(115, 64), (115, _error_y(-0.12))])


def plot_heat_capacity_errors(rows: Sequence[tuple[float, float, float]], path: Path) -> None:
    """Сравнить на диаграмме два способа расчёта теплоёмкости водяного пара.

    Строка содержит температуру в К и отклонения от справочных данных
    для уравнения Шомейта и кусочной аппроксимации в Дж/(моль·К).
    """
    figure = _SvgFigure(610)
    _draw_error_axes(figure)

    zero_y = _error_y(0)
    for index, (temperature, shomate_error, interval_error) in enumerate(rows):
        center_x = 192 + index * 137
        figure.label(center_x, 484, str(int(temperature)))
        for offset, error, color in ((-34, shomate_error, BLUE), (2, interval_error, RED)):
            value_y = _error_y(error)
            figure.bar(center_x + offset, min(value_y, zero_y), 32, abs(value_y - zero_y), color)

    figure.label(960, 531, "Температура, К", "end")
    for legend_x, label, color in (
        (53, "Уравнение Шомейта", BLUE),
        (485, "Кусочная аппроксимация", RED),
    ):
        figure.bar(legend_x, 562, 44, 24, color)
        figure.label(legend_x + 61, 585, label, "start")
    figure.save(path)


def _volume_x(specific_volume: float) -> float:
    return 91 + 709 * specific_volume


def _pressure_y(pressure: float) -> float:
    return 488 - 8.36e-5 * pressure


def _draw_adiabat_axes(figure: _SvgFigure) -> None:
    figure.label(10, 35, "Давление, МПа", "start")
    for pressure_mpa in range(6):
        tick_y = _pressure_y(pressure_mpa * 1e6)
        figure.line([(_volume_x(0), tick_y), (_volume_x(1.2), tick_y)], GRID)
        figure.label(_volume_x(0) - 15, tick_y + 11, str(pressure_mpa), "end")
    for tick_index in range(7):
        tick_volume = tick_index / 5
        tick_x = _volume_x(tick_volume)
        figure.line([(tick_x, 54), (tick_x, _pressure_y(0))], GRID)
        figure.label(tick_x, 529, _format_tick(tick_volume, 1))
    figure.line(
        [(_volume_x(0), 54), (_volume_x(0), _pressure_y(0)), (_volume_x(1.2), _pressure_y(0))]
    )


def _pv_point(pressure: float, specific_volume: float) -> tuple[float, float]:
    return _volume_x(specific_volume), _pressure_y(pressure)


def _draw_reference_marker(figure: _SvgFigure, point: TabulatedState) -> None:
    point_x, point_y = _pv_point(point.pressure, point.specific_volume)
    figure.line(
        [(point_x, point_y), (point_x + 60, point_y - 75), (point_x + 397, point_y - 75)],
        INK,
    )
    figure.label(point_x + 61, point_y - 87, "Точка Чепмена – Жуге", "start", font_size=32)
    figure.dot(point_x, point_y, INK, 10)


def plot_adiabats(
    frozen: Sequence[tuple[float, float]],
    equilibrium: Sequence[TabulatedState],
    point: TabulatedState,
    path: Path,
) -> None:
    """Сохранить обе адиабаты и отметить выбранное табличное состояние.

    Каждый элемент frozen содержит давление в Па и удельный объём в м³/кг.
    """
    figure = _SvgFigure(647)
    _draw_adiabat_axes(figure)

    figure.line((_pv_point(pressure, volume) for pressure, volume in frozen), BLUE, 5)
    figure.line(
        (_pv_point(state.pressure, state.specific_volume) for state in equilibrium),
        RED,
        5,
        dashed=True,
    )
    _draw_reference_marker(figure, point)

    figure.label(960, 573, "Удельный объём, м³/кг", "end")
    figure.line([(44, 617), (119, 617)], BLUE, 5)
    figure.label(134, 627, "Постоянный состав", "start")
    figure.line([(510, 617), (590, 617)], RED, 5, dashed=True)
    figure.label(604, 627, "Равновесный состав", "start")
    figure.save(path)
