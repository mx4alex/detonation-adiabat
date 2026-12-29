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
            for name, error in zip(("Cp", "S°", "Q", "Φ°"), max_errors, strict=True)
        )
    )


def _balance_summary(mixture: MixtureCheck) -> str:
    states = mixture.frozen_checks + mixture.product_checks
    max_energy = max(abs(row.energy_residual) for row in states)
    max_potential = max(
        row.equilibrium_residual
        for row in mixture.product_checks
        if row.equilibrium_residual is not None
    )
    pairs = mixture.common_pressures
    higher = sum(row.temperature_difference > 0 and row.volume_difference > 0 for row in pairs)
    return (
        f"При {higher} из {len(pairs)} общих давлений у продуктов выше температура "
        "и больше удельный объём.\n"
        f"Число проверенных состояний — {len(states)}. Максимальная невязка уравнения Гюгонио "
        f"равна {max_energy:.6g} Дж/кг.\n"
        f"Для {len(mixture.product_checks)} табличных составов продуктов максимальная "
        f"невязка условий равновесия равна {max_potential:.6g} Дж/моль.\n"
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
        f"{_balance_summary(mixture)}"
        f"Сразу за фронтом той же волны p = {mixture.front.pressure / 1e6:.6f} МПа, "
        f"T = {mixture.front.temperature:.2f} К, v = {mixture.front.specific_volume:.6f} м³/кг.\n"
        f"В файле equilibrium_states.csv выбрана строка {mixture.cj_index + 1} "
        f"из {len(mixture.equilibrium)}, "
        f"p = {point.pressure:.5f} Па, T = {point.temperature:.8f} К, "
        f"D = {point.wave_speed:.8f} м/с, D − u − a = {point.speed_residual:.6g} м/с.\n"
    )


def _shomate_rows(rows: tuple[ShomateComparison, ...]) -> Iterator[tuple[str | float, ...]]:
    for comparison in rows:
        reference, calculated = comparison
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
            *reference.tabulated,
            *comparison.tabulated_errors,
        )


def _write_gas_results(result: VerificationResult, out: Path) -> None:
    write_csv(
        out / "nir.csv",
        "gas T_K Cp Cp_control h h_control S S_control Cp_tab S_tab h_tab dCp dS dh",
        _shomate_rows(result.shomate),
    )
    write_csv(
        out / "water.csv",
        "T_K Cp_tab Cp_shomate Cp_intervals dCp_shomate dCp_intervals",
        result.water,
    )
    write_csv(
        out / "thermo.csv",
        "gas T_K region Cp S h Phi Cp_ref S_ref h_ref Phi_ref dCp dS dh dPhi interval",
        (
            (
                row.formula,
                row.temperature,
                row.region,
                *row.calculated,
                *row.reference,
                *row.errors,
                row.interval_number,
            )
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
    write_csv(
        out / "balances.csv",
        "branch row p_Pa h_J_kg s_J_kgK cp_frozen_J_kgK dv_m3_kg dh_J_kg ds_J_kgK "
        "max_atoms_mol_kg mass_speed_m_s momentum_Pa hugoniot_J_kg equilibrium_J_mol",
        (
            (branch, number, *check)
            for branch, checks in (
                ("frozen", mixture.frozen_checks),
                ("equilibrium", mixture.product_checks),
            )
            for number, check in enumerate(checks, 1)
        ),
    )
    write_csv(
        out / "comparison.csv",
        "p_Pa T_frozen_K T_products_K dT_K v_frozen_m3_kg v_products_m3_kg dv_m3_kg "
        "D_frozen_m_s D_products_m_s",
        mixture.common_pressures,
    )
    point = mixture.cj_state
    write_csv(
        out / "wave.csv",
        "state D_m_s p_Pa T_K v_m3_kg",
        (
            ("initial", point.wave_speed, *mixture.initial),
            ("front", point.wave_speed, *mixture.front),
            (
                "products",
                point.wave_speed,
                point.pressure,
                point.temperature,
                point.specific_volume,
            ),
        ),
    )
    frozen_curve = [(row.pressure, row.specific_volume) for row in mixture.frozen]
    plot_adiabats(
        frozen_curve, mixture.equilibrium, point, mixture.cj_line, mixture.front, out / "pv.svg"
    )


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
