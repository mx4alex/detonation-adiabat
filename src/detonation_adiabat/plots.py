"""Две диаграммы для контрольного примера в масштабе рисунков отчёта."""

from collections.abc import Iterable, Sequence
from html import escape
from pathlib import Path

from .curves import MichelsonLine, TabulatedState, WaveState

BLUE = "#155278"
RED = "#a34018"
INK = "#12212b"
GRID = "#d4dde2"
AXIS = "#33404b"
DASHED = "5 2"
DASH_DOT = "7 2.8 1.3 2.8"

Point = tuple[float, float]


class _SvgFigure:
    def __init__(self, height: int) -> None:
        self._elements = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="426" height="{height}" '
            f'viewBox="0 0 426 {height}" font-size="10.4" fill="{INK}" '
            'font-family="Times New Roman, Liberation Serif, serif" '
            'stroke-linecap="round" stroke-linejoin="round">',
            '<rect width="100%" height="100%" fill="white"/>',
        ]

    def label(self, x: float, y: float, value: str, anchor: str = "middle") -> None:
        self._elements.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}">{escape(value)}</text>'
        )

    def line(
        self, points: Iterable[Point], color: str = AXIS, width: float = 0.6, dash: str = ""
    ) -> None:
        coordinates = " ".join(f"{x:.4f},{y:.4f}" for x, y in points)
        pattern = f' stroke-dasharray="{dash}"' if dash else ""
        self._elements.append(
            f'<polyline points="{coordinates}" fill="none" stroke="{color}" '
            f'stroke-width="{width}"{pattern}/>'
        )

    def dot(self, x: float, y: float) -> None:
        self._elements.append(
            f'<circle cx="{x}" cy="{y}" r="2.95" stroke="white" stroke-width="0.85"/>'
        )

    def bar(self, x: float, y: float, width: float, height: float, color: str) -> None:
        self._elements.append(
            f'<rect x="{x}" y="{y}" width="{width}" height="{height}" fill="{color}"/>'
        )

    def save(self, path: Path) -> None:
        path.write_text("\n".join([*self._elements, "</svg>"]), encoding="utf-8")


def _format_tick(value: float) -> str:
    return f"{value:g}".replace(".", ",").replace("-", "−")


def _error_y(error: float) -> float:
    return 20 + 102 * (0.04 - error) / 0.16


def plot_heat_capacity_errors(rows: Sequence[tuple[float, float, float]], path: Path) -> None:
    """Температура в К и два отклонения от справочной теплоёмкости пара в Дж/(моль·К)."""
    figure = _SvgFigure(144)
    figure.label(1, 10, "Отклонение, Дж/(моль·К)", "start")
    for x, text, color in [(190, "Уравнение Шомейта", BLUE), (321, "По интервалам", RED)]:
        figure.bar(x, 3.6, 13, 6.4, color)
        figure.label(x + 17, 10, text, "start")
    for tick in (-0.12, -0.08, -0.04, 0.0, 0.04):
        y = _error_y(tick)
        figure.label(33, y + 3.25, _format_tick(tick), "end")
        figure.line([(39, y), (416, y)], GRID, 0.45)

    zero_y = _error_y(0)
    for index, (temperature, shomate_error, interval_error) in enumerate(rows):
        center = 39 + 377 * (index + 0.5) / len(rows)
        figure.label(center, 133, _format_tick(temperature))
        for offset, error, color in [(-13.2, shomate_error, BLUE), (1.2, interval_error, RED)]:
            y = _error_y(error)
            figure.bar(center + offset, min(y, zero_y), 12, abs(y - zero_y), color)
    figure.line([(39, zero_y), (416, zero_y)])
    figure.line([(39, 20), (39, 122)])
    figure.label(419, 141, "T, К", "end")
    figure.save(path)


def _pv_point(pressure: float, volume: float) -> Point:
    return 26 + 391 * volume / 1.25, 152 - 136 * pressure / 5.15e6


def _draw_adiabat_axes(figure: _SvgFigure) -> None:
    figure.label(8, 10, "p, МПа", "start")
    figure.label(417, 176, "v, м³/кг", "end")
    for pressure_mpa in range(6):
        _, y = _pv_point(pressure_mpa * 1e6, 0)
        figure.line([(26, y), (417, y)], GRID, 0.42)
        figure.label(19, y + 3.1, str(pressure_mpa), "end")
    for index in range(1, 7):
        x, _ = _pv_point(0, index / 5)
        figure.line([(x, 16), (x, 152)], GRID, 0.42)
        figure.label(x, 163, f"{index / 5:.1f}".replace(".", ","))
    figure.line([(26, 16), (26, 152), (417, 152)])
    figure.bar(258, 8, 159, 44, "white")
    for y, text, color, dash in (
        (18, "Ударная адиабата", BLUE, ""),
        (32, "Детонационная адиабата", RED, DASHED),
        (46, "Прямая Михельсона", INK, DASH_DOT),
    ):
        figure.line([(262, y), (288, y)], color, 1 if dash == DASH_DOT else 1.45, dash)
        figure.label(293, y + 3.3, text, "start")


def plot_adiabats(
    frozen: Sequence[tuple[float, float]],
    equilibrium: Sequence[TabulatedState],
    point: TabulatedState,
    line: MichelsonLine,
    front: WaveState,
    path: Path,
) -> None:
    """Показать обе адиабаты, начальное состояние и прямую для табличной точки ЧЖ."""
    figure = _SvgFigure(178)
    _draw_adiabat_axes(figure)
    figure.line((_pv_point(p, v) for p, v in frozen), BLUE, 1.55)
    figure.line(
        (_pv_point(row.pressure, row.specific_volume) for row in equilibrium),
        RED,
        1.55,
        DASHED,
    )

    start = _pv_point(line.initial_pressure, line.initial_volume)
    figure.line([_pv_point(line.pressure_at(0.06), 0.06), start], INK, 1, DASH_DOT)
    figure.dot(*start)
    figure.label(start[0] - 1, start[1] - 7, "O")
    front_x, front_y = _pv_point(front.pressure, front.specific_volume)
    figure.dot(front_x, front_y)
    figure.label(front_x - 8, front_y - 6, "Ф")
    x, y = _pv_point(point.pressure, point.specific_volume)
    figure.dot(x, y)
    figure.line([(x + 1, y - 3), (x + 14, y - 22)], INK, 0.55)
    figure.label(x + 16, y - 19, "Чепмен – Жуге", "start")
    figure.save(path)
