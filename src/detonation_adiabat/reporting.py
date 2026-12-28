"""Сводка, таблицы и рисунки по результатам одной проверки."""

from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from tempfile import TemporaryDirectory

from .checks import (
    SHOMATE_VALUE_COUNT,
    IntervalComparison,
    MixtureCheck,
    ShomateComparison,
    VerificationResult,
)
from .csv_tables import write_csv
from .plots import plot_adiabats, plot_heat_capacity_errors
from .shomate import GasProperties
from .thermo_data import ThermodynamicProperties


def _interval_summary(rows: tuple[IntervalComparison, ...]) -> str:
    counts = Counter(row.region for row in rows)
    max_errors = [0.0] * len(ThermodynamicProperties._fields)
    for row in rows:
        if row.region == "inside":
            for index, error in enumerate(row.errors):
                max_errors[index] = max(max_errors[index], abs(error))
    return (
        f"В thermo_control.csv проверено {len(rows)} строк "
        f"({len(rows) * len(max_errors)} значений).\n"
        f"Число точек в пределах интервалов — {counts['inside']}, "
        f"ниже диапазона — {counts['below']}, выше — {counts['above']}.\n"
        "Максимальные по модулю отклонения в пределах интервалов (СИ)\n"
        + ", ".join(
            f"{name} = {error:.6g}"
            for name, error in zip(("Cp", "S", "h", "Phi"), max_errors, strict=True)
        )
    )


def format_summary(result: VerificationResult) -> str:
    count = len(result.shomate) * len(GasProperties._fields)
    mixture = result.mixture
    point = mixture.cj_state
    return (
        "После округления с данными nir_control.csv совпали "
        f"{count} из {SHOMATE_VALUE_COUNT} значений.\n"
        f"{_interval_summary(result.intervals)}\n"
        f"Число проверенных состояний смеси постоянного состава — {len(mixture.frozen)}.\n"
        f"Максимумы |ΔT| = {mixture.max_temperature_error:.6g} К, "
        f"|Δv| = {mixture.max_volume_error:.6g} м³/кг.\n"
        f"В файле equilibrium_states.csv выбрана строка {mixture.cj_index + 1} "
        f"из {len(mixture.equilibrium)}, "
        f"p = {point.pressure:.5f} Па, T = {point.temperature:.8f} К, "
        f"D = {point.wave_speed:.8f} м/с, D − u − a = {point.speed_residual:.6g} м/с.\n"
    )


def _shomate_rows(rows: tuple[ShomateComparison, ...]) -> Iterator[tuple[str | float, ...]]:
    for reference, calculated in rows:
        control = reference.control
        yield (
            reference.formula,
            reference.temperature,
            calculated.cp,
            control.cp,
            calculated.enthalpy,
            control.enthalpy,
            calculated.entropy,
            control.entropy,
        )


def _write_gas_results(result: VerificationResult, out: Path) -> None:
    write_csv(
        out / "nir.csv",
        "gas T_K Cp Cp_control h h_control S S_control",
        _shomate_rows(result.shomate),
    )
    write_csv(
        out / "water.csv",
        "T_K Cp_tab Cp_shomate Cp_intervals dCp_shomate dCp_intervals",
        result.water,
    )
    write_csv(
        out / "thermo.csv",
        "gas T_K region Cp S h Phi Cp_ref S_ref h_ref Phi_ref dCp dS dh dPhi",
        (
            (row.formula, row.temperature, row.region, *row.calculated, *row.reference, *row.errors)
            for row in result.intervals
        ),
    )
    plot_heat_capacity_errors(
        [(row.temperature, row.shomate_error, row.interval_error) for row in result.water],
        out / "water.svg",
    )


def _write_mixture_results(mixture: MixtureCheck, out: Path) -> None:
    write_csv(
        out / "frozen.csv",
        "p_Pa T_K ref_T_K dT_K v_m3_kg ref_v_m3_kg dv_m3_kg residual_J_kg",
        mixture.frozen,
    )
    write_csv(
        out / "equilibrium.csv",
        "row p_Pa T_K v_m3_kg D_m_s u_m_s a_m_s residual_m_s",
        (
            (
                row_number,
                state.pressure,
                state.temperature,
                state.specific_volume,
                state.wave_speed,
                state.flow_speed,
                state.equilibrium_sound_speed,
                state.speed_residual,
            )
            for row_number, state in enumerate(mixture.equilibrium, start=1)
        ),
    )
    frozen_curve = [(row.pressure, row.specific_volume) for row in mixture.frozen]
    plot_adiabats(frozen_curve, mixture.equilibrium, mixture.cj_state, out / "pv.svg")


def _publish(staging_dir: Path, out: Path) -> None:
    out.mkdir(exist_ok=True)
    files = [(path, out / path.name) for path in staging_dir.iterdir()]
    for _, destination in files:
        if destination.is_dir():
            raise IsADirectoryError(f"Вместо файла обнаружен каталог {destination}")
    for source, destination in files:
        source.replace(destination)


def write_report(result: VerificationResult, out: Path) -> str:
    """Подготовить все файлы во временном каталоге до замены прежних результатов."""
    summary = format_summary(result)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".adiabat-") as temp_dir:
        staging_dir = Path(temp_dir)
        _write_gas_results(result, staging_dir)
        _write_mixture_results(result.mixture, staging_dir)
        (staging_dir / "results.txt").write_text(summary, encoding="utf-8")
        _publish(staging_dir, out)
    return summary
