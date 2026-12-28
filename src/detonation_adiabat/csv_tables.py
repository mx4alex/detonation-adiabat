import csv
from collections.abc import Iterable, Iterator
from math import isfinite
from pathlib import Path
from typing import TextIO

_ENCODING = "utf-8-sig"
_DELIMITER = ";"


class TableRow(dict[str, str | float]):
    """Поля gas и phase содержат текст, остальные поля числовые."""

    def text(self, key: str) -> str:
        value = self[key]
        if not isinstance(value, str):
            raise TypeError(f"Столбец {key} содержит числа")
        return value

    def number(self, key: str) -> float:
        value = self[key]
        if not isinstance(value, float):
            raise TypeError(f"Столбец {key} содержит текст")
        return value


def _parse_cell(column: str, cell: str, location: str) -> float | str:
    value = cell.strip()
    if not value:
        raise ValueError(f"{location} — пустое поле {column}")
    if column in {"gas", "phase"}:
        return value
    try:
        number = float(value)
    except ValueError:
        raise ValueError(f"{location} — требуется число в поле {column}") from None
    if not isfinite(number):
        raise ValueError(f"{location} — неконечное число в поле {column}")
    return number


def _validate_header(path: Path, header: list[str], columns: str, optional: str) -> None:
    if not header or not all(header) or len(set(header)) != len(header):
        raise ValueError(f"{path.name} — отсутствует заголовок или повторяются имена полей")
    required_columns = set(columns.split())
    missing_columns = required_columns.difference(header)
    if missing_columns:
        raise ValueError(f"{path.name} — отсутствуют поля " + ", ".join(sorted(missing_columns)))
    unknown_columns = set(header) - required_columns - set(optional.split())
    if unknown_columns:
        raise ValueError(f"{path.name} — неизвестные столбцы " + ", ".join(sorted(unknown_columns)))


def _csv_records(stream: TextIO, filename: str) -> Iterator[tuple[int, list[str]]]:
    reader = csv.reader(stream, delimiter=_DELIMITER, strict=True)
    try:
        for cells in reader:
            yield reader.line_num, cells
    except csv.Error as exc:
        raise ValueError(f"{filename}, строка {reader.line_num} — неверный формат CSV") from exc
    except UnicodeDecodeError as exc:
        raise ValueError(f"{filename} — требуется кодировка UTF-8") from exc


def read_table(path: str | Path, columns: str, *, optional: str = "") -> Iterator[TableRow]:
    """Прочитать непустую таблицу. Порядок столбцов в файле произвольный."""
    path = Path(path)
    with path.open(encoding=_ENCODING, newline="") as stream:
        records = _csv_records(stream, path.name)
        _, first_row = next(records, (0, []))
        header = [column.strip() for column in first_row]
        _validate_header(path, header, columns, optional)

        has_data = False
        for line_number, cells in records:
            if not cells:
                continue
            location = f"{path.name}, строка {line_number}"
            if len(cells) != len(header):
                raise ValueError(f"{location} — неверное число полей")
            has_data = True
            yield TableRow(
                (column, _parse_cell(column, cell, location))
                for column, cell in zip(header, cells, strict=True)
            )
        if not has_data:
            raise ValueError(f"{path.name} — отсутствуют строки данных")


def write_csv(path: Path, header: str, rows: Iterable[Iterable[object]]) -> None:
    """Записать CSV в UTF-8 с BOM. Имена столбцов в header разделены пробелами."""
    with path.open("w", newline="", encoding=_ENCODING) as file:
        writer = csv.writer(file, delimiter=_DELIMITER)
        writer.writerow(header.split())
        writer.writerows(rows)
