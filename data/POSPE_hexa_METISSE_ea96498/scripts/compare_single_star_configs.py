#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


@dataclass(frozen=True)
class Config:
    label: str
    engine: str
    z: float


def apply_plot_style() -> None:
    try:
        import scienceplots  # noqa: F401

        plt.style.use(["science", "notebook"])
    except Exception:
        plt.style.use("default")
    plt.rc("font", family="serif")
    plt.rc("text", usetex=False)
    plt.rc("xtick", labelsize=14)
    plt.rc("ytick", labelsize=14)


def parse_config(value: str) -> Config:
    parts = [part.strip() for part in value.split(",")]
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "config must look like LABEL,ENGINE,Z ; for example sse_Z0p02,SSE,0.02"
        )
    label, engine, z_text = parts
    engine_upper = engine.upper()
    if engine_upper not in {"SSE", "METISSE"}:
        raise argparse.ArgumentTypeError(f"unknown engine {engine!r}; use SSE or METISSE")
    try:
        z = float(z_text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"invalid metallicity {z_text!r}") from exc
    return Config(label=label, engine=engine_upper, z=z)


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Compare arbitrary SSE/METISSE single-star configurations."
    )
    parser.add_argument("--mass", type=float, required=True, help="Initial mass in Msun")
    parser.add_argument(
        "--config",
        action="append",
        type=parse_config,
        required=True,
        help="Comparison configuration: LABEL,ENGINE,Z",
    )
    parser.add_argument(
        "--max-time-myr",
        type=float,
        default=None,
        help="Optional x-axis limit in Myr. If omitted, uses ~5%% past the latest BH formation time.",
    )
    parser.add_argument(
        "--sse-helper",
        type=Path,
        default=root / "SSE" / "sse_cl",
        help="Path to the SSE helper binary.",
    )
    parser.add_argument(
        "--metisse-helper",
        type=Path,
        default=root / "METISSE_bridge" / "run_sse_cl_metisse.sh",
        help="Path to the METISSE helper wrapper.",
    )
    parser.add_argument(
        "--metisse-hydrogen-dir",
        type=Path,
        default=None,
        help="Optional METISSE hydrogen track directory for non-default metallicity.",
    )
    parser.add_argument(
        "--metisse-helium-dir",
        type=Path,
        default=None,
        help="Optional METISSE helium track directory for non-default metallicity.",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=root / "outputs" / "figures",
        help="Directory for CSVs and figures.",
    )
    parser.add_argument(
        "--stem",
        type=str,
        default=None,
        help="Optional output stem. Defaults to mass-based auto naming.",
    )
    return parser.parse_args()


def parse_helper_track(text: str) -> tuple[list[float], np.ndarray]:
    lines = [line.rstrip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("helper produced no output")
    nbreaks = int(float(lines[0].split()[0]))
    header_idx = None
    for idx, line in enumerate(lines):
        if "Tev(Myr)" in line and "type" in line:
            header_idx = idx
            break
    if header_idx is None:
        raise ValueError("could not find helper header")
    break_times = [float(lines[i].split()[0]) for i in range(1, 1 + nbreaks)]
    rows: list[list[float]] = []
    for line in lines[header_idx + 1 :]:
        parts = line.split()
        if len(parts) >= 11:
            rows.append([float(x) for x in parts[:11]])
    if not rows:
        raise ValueError("helper produced no data rows")
    return break_times, np.asarray(rows, dtype=float)


def choose_helper(config: Config, sse_helper: Path, metisse_helper: Path) -> Path:
    return sse_helper if config.engine == "SSE" else metisse_helper


def run_helper(
    helper: Path,
    config: Config,
    mass: float,
    metisse_h_dir: Path | None,
    metisse_he_dir: Path | None,
) -> tuple[list[float], np.ndarray]:
    env = os.environ.copy()
    env["OSPE_STELLAR_Z"] = f"{config.z:.8g}"
    if config.engine == "METISSE":
        if metisse_h_dir is not None:
            env["METISSE_BRIDGE_HYDROGEN_DIR"] = str(metisse_h_dir)
        if metisse_he_dir is not None:
            env["METISSE_BRIDGE_HELIUM_DIR"] = str(metisse_he_dir)
    try:
        completed = subprocess.run(
            [str(helper), f"{mass:.8g}"],
            check=True,
            capture_output=True,
            text=True,
            env=env,
        )
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        stdout = (exc.stdout or "").strip()
        details = stderr or stdout or f"helper exited with code {exc.returncode}"
        raise RuntimeError(
            f"{config.engine} helper failed for mass={mass:g}, Z={config.z:g}: {details}"
        ) from exc
    return parse_helper_track(completed.stdout)


def first_time_with_type(rows: np.ndarray, type_code: int) -> float | None:
    hits = np.where(rows[:, 1].astype(int) == type_code)[0]
    if hits.size == 0:
        return None
    return float(rows[hits[0], 0])


def choose_xmax(series: dict[str, tuple[Config, list[float], np.ndarray]], max_time_myr: float | None) -> float:
    if max_time_myr is not None:
        return max_time_myr
    bh_times = [first_time_with_type(rows, 14) for _, _, rows in series.values()]
    finite_bh = [value for value in bh_times if value is not None and math.isfinite(value)]
    if finite_bh:
        return 1.05 * max(finite_bh)
    last_times = [float(rows[-1, 0]) for _, _, rows in series.values()]
    return 0.2 * max(last_times)


def save_track_csv(path: Path, rows: np.ndarray) -> None:
    headers = [
        "Tev_Myr",
        "type",
        "Mo_Msun",
        "Mt_Msun",
        "log10L",
        "log10R",
        "log10Teff",
        "Mc_Msun",
        "Menv_Msun",
        "epoch_Myr",
        "spin_rad_per_yr",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(headers)
        writer.writerows(rows.tolist())


def write_summary_csv(path: Path, series: dict[str, tuple[Config, list[float], np.ndarray]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "label",
                "engine",
                "z",
                "n_rows",
                "first_type13_myr",
                "first_type14_myr",
                "final_type",
                "final_mass_msun",
                "final_log10R",
                "final_epoch_myr",
            ]
        )
        for label, (config, _breaks, rows) in series.items():
            writer.writerow(
                [
                    label,
                    config.engine,
                    config.z,
                    rows.shape[0],
                    first_time_with_type(rows, 13),
                    first_time_with_type(rows, 14),
                    int(rows[-1, 1]),
                    float(rows[-1, 3]),
                    float(rows[-1, 5]),
                    float(rows[-1, 9]),
                ]
            )


def plot_series(
    series: dict[str, tuple[Config, list[float], np.ndarray]],
    mass: float,
    outbase: Path,
    x_max: float,
) -> None:
    apply_plot_style()
    palette = ["#0072b2", "#d55e00", "#009e73", "#cc79a7", "#56b4e9", "#e69f00"]

    fig, axes = plt.subplots(
        4,
        1,
        figsize=(10.8, 12.8),
        sharex=True,
        gridspec_kw={"hspace": 0.06},
    )

    for ax in axes:
        ax.grid(alpha=0.2, lw=0.6)
        ax.tick_params(which="both", direction="in", top=True, right=True)

    for idx, (label, (config, _breaks, rows)) in enumerate(series.items()):
        color = palette[idx % len(palette)]
        t = rows[:, 0]
        mask = t <= x_max
        line_label = f"{label} ({config.engine}, Z={config.z:g})"
        axes[0].plot(t[mask], rows[mask, 3], color=color, lw=2.3, label=line_label)
        axes[1].plot(t[mask], rows[mask, 4], color=color, lw=2.1)
        axes[2].plot(t[mask], 10.0 ** rows[mask, 5], color=color, lw=2.1)
        axes[3].step(t[mask], rows[mask, 1], where="post", color=color, lw=2.0)

        bh_time = first_time_with_type(rows, 14)
        if bh_time is not None and bh_time <= x_max:
            for ax in axes:
                ax.axvline(bh_time, color=color, lw=1.0, ls=":", alpha=0.8)

    axes[0].set_ylabel(r"$M_{\rm t}\,[M_\odot]$", fontsize=18)
    axes[1].set_ylabel(r"$\log_{10}(L/L_\odot)$", fontsize=18)
    axes[2].set_ylabel(r"$R\,[R_\odot]$", fontsize=18)
    axes[2].set_yscale("log")
    axes[3].set_ylabel("type", fontsize=18)
    axes[3].set_xlabel("time [Myr]", fontsize=18)
    axes[0].legend(frameon=False, fontsize=11, loc="best")
    axes[0].set_title(rf"Single-Star BH Window: $M_0={mass:g}\,M_\odot$", fontsize=18)
    axes[3].set_xlim(0.0, x_max)

    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outbase.with_suffix(".png"), dpi=240, bbox_inches="tight")
    fig.savefig(outbase.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    series: dict[str, tuple[Config, list[float], np.ndarray]] = {}
    for config in args.config:
        helper = choose_helper(config, args.sse_helper, args.metisse_helper)
        breaks, rows = run_helper(
            helper,
            config,
            args.mass,
            args.metisse_hydrogen_dir,
            args.metisse_helium_dir,
        )
        series[config.label] = (config, breaks, rows)
        stem_piece = f"{config.label}_{config.engine}_Z{config.z:g}".replace(".", "p")
        save_track_csv(args.outdir / f"{stem_piece}_track.csv", rows)

    stem = args.stem or f"single_star_config_compare_{args.mass:g}Msun".replace(".", "p")
    write_summary_csv(args.outdir / f"{stem}_summary.csv", series)
    x_max = choose_xmax(series, args.max_time_myr)
    plot_series(series, args.mass, args.outdir / stem, x_max)


if __name__ == "__main__":
    main()
