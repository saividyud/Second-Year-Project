#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


COLUMNS = [
    "sur",
    "t",
    "e1",
    "e2",
    "g1",
    "g2",
    "a1",
    "i1",
    "i2",
    "i_mut",
    "spin1h",
    "spintot",
    "beta",
    "vp",
    "spin1e",
    "spin1q",
    "spin2e",
    "spin2q",
    "spin2h",
    "htot",
    "m1",
    "R1",
    "m2",
    "R2",
    "a2",
    "m3",
    "Roche1",
    "fill_proxy",
    "type1",
    "type2",
    "type3",
    "beta2",
    "gamma",
    "gamma2",
]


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
    plt.rc("xtick", labelsize=13)
    plt.rc("ytick", labelsize=13)


def parse_config(value: str) -> Config:
    parts = [part.strip() for part in value.split(",")]
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "config must look like LABEL,ENGINE,Z ; for example metisse_Z0p02,METISSE,0.02"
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
        description="Compare arbitrary OSPE hexa triple configurations."
    )
    parser.add_argument(
        "--case-dir",
        type=Path,
        required=True,
        help="Case directory containing triple.inN",
    )
    parser.add_argument("--case-num", type=int, default=1, help="Input file number N")
    parser.add_argument(
        "--config",
        action="append",
        type=parse_config,
        required=True,
        help="Comparison configuration: LABEL,ENGINE,Z",
    )
    parser.add_argument(
        "--output-lines",
        type=int,
        default=200,
        help="Requested number of saved output lines per run",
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
        help="Directory for saved run products and figures.",
    )
    parser.add_argument(
        "--stem",
        type=str,
        default=None,
        help="Optional output stem. Defaults to case-based auto naming.",
    )
    parser.add_argument(
        "--title",
        type=str,
        default=None,
        help="Optional figure title. Defaults to the case directory name.",
    )
    return parser.parse_args()


def col(data: np.ndarray, name: str) -> np.ndarray:
    return data[:, COLUMNS.index(name)]


def run_config(
    root: Path,
    case_dir: Path,
    case_num: int,
    config: Config,
    output_lines: int,
    outdir: Path,
    metisse_h_dir: Path | None,
    metisse_he_dir: Path | None,
) -> tuple[np.ndarray, Path, Path]:
    octupole = root / "octupole"
    if not octupole.exists():
        raise FileNotFoundError(f"Missing executable: {octupole}")

    out_path = outdir / f"{config.label}_output_{case_num}.txt"
    err_path = outdir / f"{config.label}_diagnostics_{case_num}.txt"

    env = os.environ.copy()
    env["OSPE_STELLAR_ENGINE"] = config.engine
    env["OSPE_STELLAR_Z"] = f"{config.z:.8g}"
    env["OSPE_NUM_OUTPUT_LINES"] = str(output_lines)
    if config.engine == "METISSE":
        if metisse_h_dir is not None:
            env["METISSE_BRIDGE_HYDROGEN_DIR"] = str(metisse_h_dir)
        if metisse_he_dir is not None:
            env["METISSE_BRIDGE_HELIUM_DIR"] = str(metisse_he_dir)

    with out_path.open("w") as stdout_handle, err_path.open("w") as stderr_handle:
        try:
            subprocess.run(
                [str(octupole), f"{case_dir}/", str(case_num)],
                cwd=root,
                env=env,
                check=True,
                stdout=stdout_handle,
                stderr=stderr_handle,
                text=True,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"{config.engine} triple run failed for case {case_dir.name}/{case_num}; "
                f"see {err_path} and {out_path}"
            ) from exc

    data = np.loadtxt(out_path, ndmin=2)
    return data, out_path, err_path


def first_compact_time_myr(data: np.ndarray) -> float | None:
    # METISSE can retain an advanced stellar-evolution type label after collapse
    # even when the radius/mass have already jumped to a compact remnant.
    hits = np.where((col(data, "type2").astype(int) >= 10) | (col(data, "R2") < 1.0e-4))[0]
    if hits.size == 0:
        return None
    return float(col(data, "t")[hits[0]] / 1.0e6)


def stop_reason(data: np.ndarray) -> str:
    final_sur = int(round(float(col(data, "sur")[-1])))
    if final_sur == 0:
        return "Roche/contact stop"
    if final_sur == 1:
        return "reached target time"
    if final_sur == 4:
        return "tidal-lock stop"
    if final_sur < 0:
        return "numerical/other stop"
    return f"sur={final_sur}"


def write_summary_csv(path: Path, series: dict[str, tuple[Config, np.ndarray, Path, Path]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "label",
                "engine",
                "z",
                "n_rows",
                "first_compact_time_myr",
                "final_sur",
                "stop_reason",
                "final_time_myr",
                "final_type1",
                "final_type2",
                "final_m1_msun",
                "final_m2_msun",
                "final_a1_au",
                "final_a2_au",
                "final_e1",
                "final_i_mut_deg",
                "output_path",
                "diagnostics_path",
            ]
        )
        for label, (config, data, out_path, err_path) in series.items():
            writer.writerow(
                [
                    label,
                    config.engine,
                    config.z,
                    data.shape[0],
                    first_compact_time_myr(data),
                    float(col(data, "sur")[-1]),
                    stop_reason(data),
                    float(col(data, "t")[-1] / 1.0e6),
                    int(col(data, "type1")[-1]),
                    int(col(data, "type2")[-1]),
                    float(col(data, "m1")[-1]),
                    float(col(data, "m2")[-1]),
                    float(col(data, "a1")[-1]),
                    float(col(data, "a2")[-1]),
                    float(col(data, "e1")[-1]),
                    float(col(data, "i_mut")[-1]),
                    out_path,
                    err_path,
                ]
            )


def plot_series(
    series: dict[str, tuple[Config, np.ndarray, Path, Path]],
    case_label: str,
    outbase: Path,
) -> None:
    apply_plot_style()
    palette = ["#0072b2", "#d55e00", "#009e73", "#cc79a7", "#56b4e9", "#e69f00"]

    fig, axes = plt.subplots(
        3,
        2,
        figsize=(13.2, 11.8),
        sharex=True,
        gridspec_kw={"hspace": 0.08, "wspace": 0.22},
    )
    flat = axes.ravel()
    for ax in flat:
        ax.grid(alpha=0.2, lw=0.6)
        ax.tick_params(which="both", direction="in", top=True, right=True)

    xmax = max(float(col(data, "t")[-1] / 1.0e6) for _cfg, data, _out, _err in series.values())

    for idx, (label, (config, data, _out, _err)) in enumerate(series.items()):
        color = palette[idx % len(palette)]
        t = col(data, "t") / 1.0e6
        legend_label = f"{label} ({config.engine}, Z={config.z:g})"
        rperi = col(data, "a1") * (1.0 - col(data, "e1"))
        m1 = col(data, "m1")
        r1 = col(data, "R1")
        show_primary = np.nanmax(np.abs(m1 - m1[0])) > 1.0e-3 or np.nanmax(np.abs(r1 - r1[0])) > 1.0e-4

        flat[0].plot(t, col(data, "m2"), color=color, lw=2.2, label=legend_label + r" $m_2$")
        if show_primary:
            flat[0].plot(t, m1, color=color, lw=1.5, ls=":", label=rf"{label} $m_1$")
        flat[1].plot(t, col(data, "R2"), color=color, lw=2.0, label=rf"$R_2$ {label}")
        if show_primary:
            flat[1].plot(t, r1, color=color, lw=1.5, ls=":", alpha=0.9, label=rf"$R_1$ {label}")
        flat[1].plot(t, rperi, color=color, lw=1.4, ls="--", alpha=0.9, label=rf"$r_{{\rm peri}}$ {label}")
        flat[2].plot(t, col(data, "a1"), color=color, lw=2.0, label=rf"$a_1$ {label}")
        flat[2].plot(t, col(data, "a2"), color=color, lw=1.4, ls="--", alpha=0.9, label=rf"$a_2$ {label}")
        flat[3].plot(t, col(data, "e1"), color=color, lw=2.0, label=rf"$e_1$ {label}")
        flat[3].plot(t, col(data, "e2"), color=color, lw=1.4, ls="--", alpha=0.9, label=rf"$e_2$ {label}")
        flat[4].step(t, col(data, "type2"), where="post", color=color, lw=2.0, label=label)
        flat[5].plot(t, col(data, "i_mut"), color=color, lw=2.0, label=label)

        compact_time = first_compact_time_myr(data)
        if compact_time is not None:
            for ax in flat:
                ax.axvline(compact_time, color=color, lw=1.0, ls=":", alpha=0.8)

        if int(round(float(col(data, "sur")[-1]))) == 0:
            stop_t = float(t[-1])
            for ax in flat:
                ax.axvline(stop_t, color=color, lw=1.1, ls="-.", alpha=0.65)
            flat[1].annotate(
                f"{label}: Roche/contact stop",
                xy=(stop_t, col(data, "R2")[-1]),
                xytext=(-8, 12),
                textcoords="offset points",
                ha="right",
                va="bottom",
                fontsize=9,
                color=color,
                bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": color, "alpha": 0.85},
            )

    flat[0].set_ylabel(r"$m_2\,[M_\odot]$", fontsize=17)
    flat[0].legend(frameon=False, fontsize=10, loc="best")
    flat[0].set_title(case_label, fontsize=17)

    flat[1].set_ylabel("radius / pericenter [AU]", fontsize=17)
    flat[1].set_yscale("log")

    flat[2].set_ylabel("semimajor axis [AU]", fontsize=17)
    flat[2].set_yscale("log")

    flat[3].set_ylabel("eccentricity", fontsize=17)

    flat[4].set_ylabel("type2", fontsize=17)

    flat[5].set_ylabel(r"$i_{\rm mut}$ [deg]", fontsize=17)

    for ax in flat:
        ax.set_xlim(0.0, xmax)
    flat[4].set_xlabel("time [Myr]", fontsize=17)
    flat[5].set_xlabel("time [Myr]", fontsize=17)

    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outbase.with_suffix(".png"), dpi=240, bbox_inches="tight")
    fig.savefig(outbase.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    root = Path(__file__).resolve().parents[1]
    args.outdir.mkdir(parents=True, exist_ok=True)

    series: dict[str, tuple[Config, np.ndarray, Path, Path]] = {}
    for config in args.config:
        data, out_path, err_path = run_config(
            root,
            args.case_dir,
            args.case_num,
            config,
            args.output_lines,
            args.outdir,
            args.metisse_hydrogen_dir,
            args.metisse_helium_dir,
        )
        series[config.label] = (config, data, out_path, err_path)

    stem = args.stem or f"triple_config_compare_{args.case_dir.name}_case{args.case_num}"
    write_summary_csv(args.outdir / f"{stem}_summary.csv", series)
    plot_series(series, args.title or args.case_dir.name, args.outdir / stem)


if __name__ == "__main__":
    main()
