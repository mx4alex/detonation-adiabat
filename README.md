# detonation-adiabat

Пакет на Python рассчитывает термодинамические свойства газов, строит ударную
адиабату смеси постоянного состава и сверяет результаты с контрольными таблицами.

Точку Чепмена – Жуге программа находит по табличным данным о равновесных
состояниях смеси. Она не рассчитывает химическое равновесие и параметры
детонации твёрдых веществ.

## Быстрый запуск

Нужен Python 3.10 или новее. Все исходные данные входят в пакет.
Выполните команду из корня репозитория на macOS или Linux.

```sh
(cd src && python3 -m detonation_adiabat --out ../results)
```

Программа выводит сводку в терминал и записывает её в `results/results.txt`.
В каталоге `results/` также сохраняются пять таблиц CSV и два графика.

- `water.svg` — отклонения теплоёмкости водяного пара от справочных значений.
- `pv.svg` — ударная и равновесная адиабаты смеси.

[Таблицы, единицы измерения и результаты проверок](docs/data.md) · [Постановка задачи ВКР](docs/model.md)

## Установка

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
detonation-adiabat
```

Параметр `--data` задаёт каталог входных CSV, `--out` — каталог результатов.
При ошибке во входных данных прежние файлы остаются без изменений.

## Использование из Python

`verify()` возвращает результаты без записи на диск. Чтобы сразу сохранить
таблицы, графики и сводку, вызовите `run()`.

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
