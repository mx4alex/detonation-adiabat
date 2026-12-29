# detonation-adiabat

Пакет на Python рассчитывает термодинамические свойства газов, строит ударную адиабату смеси постоянного состава и сверяет результаты с контрольными таблицами.

Для 49 заданных составов продуктов программа проверяет балансы элементов и условия химического равновесия, строит детонационную адиабату и находит ближайшую к точке Чепмена – Жуге строку. Состав продуктов берётся из таблицы.

## Быстрый запуск

```sh
cd src && python3 -m detonation_adiabat --out ../results
```

Программа выводит сводку в терминал и записывает её в `results/results.txt`.
В каталоге `results/` также сохраняются восемь таблиц CSV и два графика.

- `water.svg` — отклонения теплоёмкости водяного пара от справочных значений.
- `pv.svg` — ударная и детонационная адиабаты, прямая Михельсона и точка Чепмена – Жуге.

[Математическая модель и проверка расчётов](docs/practice.md) · [Формат данных](docs/data.md)

## Установка

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
detonation-adiabat
```

Параметр `--data` задаёт каталог с исходными CSV-файлами, а `--out` — каталог результатов.
При ошибке во входных данных прежние файлы остаются без изменений.

## Использование из Python

Функция `verify()` возвращает результаты без записи на диск. Чтобы сохранить
таблицы, графики и сводку, вызовите `run()` из того же пакета.

```python
from detonation_adiabat import verify
from detonation_adiabat.reporting import format_summary

result = verify()
print(format_summary(result), end="")
```

## Разработка

```sh
python -m pip install -e ".[dev]"
python -m unittest discover -s tests
ruff check src tests
ruff format --check src tests
python -m mypy
python -m build
```
