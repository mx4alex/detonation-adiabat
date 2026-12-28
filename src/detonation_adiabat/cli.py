import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from .verification import DEFAULT_DATA, run


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="detonation-adiabat",
        description="Проверить расчёты по таблицам и сохранить графики и сводку.",
    )
    parser.add_argument(
        "--data",
        type=Path,
        default=DEFAULT_DATA,
        metavar="DIR",
        help="каталог семи CSV (по умолчанию встроенный пример)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results"),
        metavar="DIR",
        help="каталог результатов (по умолчанию ./results)",
    )
    args = parser.parse_args(argv)
    try:
        summary = run(args.data, args.out)
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"Ошибка: {exc}", file=sys.stderr)
        return 1
    print(summary, end="")
    return 0
