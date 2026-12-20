#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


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

LABEL_SIZE = 18
TICK_SIZE = 14
LEGEND_SIZE = 12


def configure_plot_style() -> None:
    texbin = "/Library/TeX/texbin"
    path = os.environ.get("PATH", "")
    if texbin not in path.split(":"):
        os.environ["PATH"] = f"{texbin}:{path}" if path else texbin

    try:
        import scienceplots  # noqa: F401

        plt.style.use(["science", "notebook"])
        plt.rc("font", family="serif")
        plt.rc("text", usetex=True)
    except Exception:
        plt.style.use("default")
        plt.rcParams.update(
            {
                "font.family": "serif",
                "text.usetex": False,
                "axes.labelsize": LABEL_SIZE,
                "xtick.labelsize": TICK_SIZE,
                "ytick.labelsize": TICK_SIZE,
            }
        )

    plt.rc("xtick", labelsize=TICK_SIZE)
    plt.rc("ytick", labelsize=TICK_SIZE)


def eggleton_roche_radius(donor_mass: np.ndarray, accretor_mass: np.ndarray, separation_au: np.ndarray) -> np.ndarray:
    q = np.asarray(donor_mass) / np.asarray(accretor_mass)
    q23 = np.power(q, 2.0 / 3.0)
    q13 = np.power(q, 1.0 / 3.0)
    return separation_au * (0.49 * q23) / (0.6 * q23 + np.log1p(q13))


def add_derived_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["i_mut"] = df["i1"] + df["i2"]
    df["r_peri"] = df["a1"] * (1.0 - df["e1"])
    df["r_apo"] = df["a1"] * (1.0 + df["e1"])
    df["R_roche_1_peri"] = eggleton_roche_radius(df["m1"], df["m2"], df["r_peri"])
    df["R_roche_2_peri"] = eggleton_roche_radius(df["m2"], df["m1"], df["r_peri"])
    df["P_in_day"] = 365.25 * np.sqrt(df["a1"] ** 3 / (df["m1"] + df["m2"]))
    df["P_circ_day"] = 365.25 * np.sqrt(df["r_peri"] ** 3 / (df["m1"] + df["m2"]))
    df["one_minus_e1"] = 1.0 - df["e1"]
    df["one_minus_e2"] = 1.0 - df["e2"]
    return df


def load_system_timeseries(run_id: int | str, output_dirs: list[str | Path], *, strict: bool = True) -> pd.DataFrame:
    run_id = str(run_id)
    pieces: list[pd.DataFrame] = []

    for idx, root in enumerate(output_dirs):
        path = Path(root) / f"output_{run_id}.txt"
        if not path.exists():
            continue

        df = pd.read_csv(path, sep=r"\s+", header=None, names=COLUMNS)
        df["source_file"] = str(path)
        df["segment_index"] = idx
        pieces.append(df)

    if not pieces:
        raise FileNotFoundError(f"No output_{run_id}.txt found in any supplied output directory.")

    combined = pd.concat(pieces, ignore_index=True)
    combined = (
        combined.sort_values(["t", "segment_index"])
        .drop_duplicates(subset="t", keep="last")
        .reset_index(drop=True)
    )
    combined = add_derived_columns(combined)

    if strict and not np.all(np.diff(combined["t"]) >= 0):
        raise ValueError("Combined time series is not monotonic in time after merge.")

    return combined


def _time_axis_setup(t_yr: np.ndarray) -> tuple[np.ndarray, str, bool]:
    t_yr = np.asarray(t_yr)
    return t_yr / 1.0e6, "Age [Myr]", np.nanmax(t_yr) >= 1.0e8


def plot_system_timeseries(
    df: pd.DataFrame,
    *,
    run_id: int | str | None = None,
    donor: int = 2,
    title: str | None = None,
    savebase: str | Path | None = None,
) -> tuple[plt.Figure, np.ndarray]:
    if donor not in {1, 2}:
        raise ValueError("donor must be 1 or 2")

    configure_plot_style()

    t_plot, xlabel, use_log_x = _time_axis_setup(df["t"].to_numpy())

    if donor == 1:
        r_donor = df["R1"].to_numpy()
        r_roche = df["R_roche_1_peri"].to_numpy()
        roche_label = r"$R_{{\rm Roche},1}$"
        donor_label = r"$R_1$"
    else:
        r_donor = df["R2"].to_numpy()
        r_roche = df["R_roche_2_peri"].to_numpy()
        roche_label = r"$R_{{\rm Roche},2}$"
        donor_label = r"$R_2$"

    fig, axes = plt.subplots(
        3,
        1,
        figsize=(10.8, 8.2),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [1.25, 0.85, 0.85], "hspace": 0.06},
    )

    for ax in axes:
        ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=TICK_SIZE)
        ax.grid(alpha=0.18, lw=0.6)
        if use_log_x:
            ax.set_xscale("log")

    ax = axes[0]
    ax.plot(t_plot, df["a2"], color="red", lw=2.0, label=r"$a_2$")
    ax.plot(t_plot, df["a1"], color="orange", lw=2.0, label=r"$a_1$")
    ax.plot(t_plot, df["r_peri"], color="0.45", lw=1.5, label=r"$r_{\rm peri}$")
    ax.plot(t_plot, r_roche, color="#00bcd4", lw=1.7, label=roche_label)
    ax.plot(t_plot, r_donor, color="#2ca02c", lw=1.5, ls="--", label=donor_label)
    ax.set_yscale("log")
    ax.set_ylabel(r"Separation [AU]", fontsize=LABEL_SIZE)
    ax.legend(frameon=False, ncol=5, fontsize=LEGEND_SIZE, loc="upper left")

    ax = axes[1]
    ax.plot(t_plot, df["i_mut"], color="#2ca02c", lw=1.8, label=r"$i_{\rm mutual}$")
    ax.set_ylabel(r"$i_{\rm mutual}$ [deg]", fontsize=LABEL_SIZE)
    ax2 = ax.twinx()
    ax2.plot(t_plot, df["one_minus_e1"], color="#8bb7ff", lw=1.3, alpha=0.95, label=r"$1-e_1$")
    ax2.set_yscale("log")
    ax2.set_ylabel(r"$1-e_1$", fontsize=LABEL_SIZE, color="#3b6fb6")
    ax2.tick_params(which="both", direction="in", top=True, right=True, labelsize=TICK_SIZE, colors="#3b6fb6")
    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [line.get_label() for line in lines], frameon=False, fontsize=LEGEND_SIZE, loc="upper right")

    ax = axes[2]
    ax.plot(t_plot, df["R1"], color="blue", lw=1.8, label=r"$R_1$")
    ax.plot(t_plot, df["R2"], color="green", lw=1.8, label=r"$R_2$")
    ax.set_yscale("log")
    ax.set_ylabel(r"Radius [AU]", fontsize=LABEL_SIZE)
    ax2 = ax.twinx()
    ax2.plot(t_plot, df["P_circ_day"], color="#7d7d7d", lw=1.2, ls="--", label=r"$P_{\rm circ}$")
    ax2.set_yscale("log")
    ax2.set_ylabel(r"$P_{\rm circ}$ [day]", fontsize=LABEL_SIZE, color="#555555")
    ax2.tick_params(which="both", direction="in", top=True, right=True, labelsize=TICK_SIZE, colors="#555555")
    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [line.get_label() for line in lines], frameon=False, fontsize=LEGEND_SIZE, loc="upper right")

    axes[-1].set_xlabel(xlabel, fontsize=LABEL_SIZE)

    segment_change_idx = np.where(np.diff(df["segment_index"].to_numpy()) > 0)[0]
    for idx in segment_change_idx:
        x = t_plot[idx + 1]
        for ax in axes:
            ax.axvline(x, color="k", lw=0.9, alpha=0.55)

    if title is None and run_id is not None:
        title = f"System {run_id}"
    if title:
        axes[0].set_title(title, fontsize=LABEL_SIZE + 1)

    if savebase is not None:
        savebase = Path(savebase)
        savebase.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(savebase.with_suffix(".png"), dpi=260, bbox_inches="tight")
        fig.savefig(savebase.with_suffix(".pdf"), bbox_inches="tight")

    return fig, axes


def plot_system_diagnostics(
    df: pd.DataFrame,
    *,
    run_id: int | str | None = None,
    title: str | None = None,
    savebase: str | Path | None = None,
) -> tuple[plt.Figure, np.ndarray]:
    configure_plot_style()

    t_plot, xlabel, use_log_x = _time_axis_setup(df["t"].to_numpy())

    fig, axes = plt.subplots(
        4,
        1,
        figsize=(10.8, 10.6),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"hspace": 0.06},
    )

    for ax in axes:
        ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=TICK_SIZE)
        ax.grid(alpha=0.18, lw=0.6)
        if use_log_x:
            ax.set_xscale("log")

    ax = axes[0]
    ax.plot(t_plot, df["m1"], lw=1.8, color="#1f77b4", label=r"$m_1$")
    ax.plot(t_plot, df["m2"], lw=1.8, color="#2ca02c", label=r"$m_2$")
    ax.plot(t_plot, df["m3"], lw=1.8, color="#d62728", label=r"$m_3$")
    ax.set_ylabel(r"Mass [$M_\odot$]", fontsize=LABEL_SIZE)
    ax.legend(frameon=False, ncol=3, fontsize=LEGEND_SIZE, loc="best")

    ax = axes[1]
    ax.plot(t_plot, df["e1"], lw=1.7, color="#8bb7ff", label=r"$e_1$")
    ax.plot(t_plot, df["e2"], lw=1.7, color="#ff7f0e", label=r"$e_2$")
    ax.set_ylabel(r"Eccentricity", fontsize=LABEL_SIZE)
    ax.set_ylim(-0.02, 1.02)
    ax.legend(frameon=False, ncol=2, fontsize=LEGEND_SIZE, loc="best")

    ax = axes[2]
    ax.plot(t_plot, df["a1"], lw=1.8, color="#ff9900", label=r"$a_1$")
    ax.plot(t_plot, df["a2"], lw=1.8, color="#cc0000", label=r"$a_2$")
    ax.set_yscale("log")
    ax.set_ylabel(r"Semi-major axis [AU]", fontsize=LABEL_SIZE)
    ax.legend(frameon=False, ncol=2, fontsize=LEGEND_SIZE, loc="best")

    ax = axes[3]
    ax.plot(t_plot, df["P_in_day"], lw=1.8, color="#555555", label=r"$P_{\rm in}$")
    ax.plot(t_plot, df["P_circ_day"], lw=1.4, ls="--", color="#999999", label=r"$P_{\rm circ}$")
    ax.set_yscale("log")
    ax.set_ylabel(r"Period [day]", fontsize=LABEL_SIZE)
    ax.set_xlabel(xlabel, fontsize=LABEL_SIZE)
    ax.legend(frameon=False, ncol=2, fontsize=LEGEND_SIZE, loc="best")

    segment_change_idx = np.where(np.diff(df["segment_index"].to_numpy()) > 0)[0]
    for idx in segment_change_idx:
        x = t_plot[idx + 1]
        for ax in axes:
            ax.axvline(x, color="k", lw=0.9, alpha=0.55)

    if title is None and run_id is not None:
        title = f"System {run_id} Diagnostics"
    if title:
        axes[0].set_title(title, fontsize=LABEL_SIZE + 1)

    if savebase is not None:
        savebase = Path(savebase)
        savebase.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(savebase.with_suffix(".png"), dpi=260, bbox_inches="tight")
        fig.savefig(savebase.with_suffix(".pdf"), bbox_inches="tight")

    return fig, axes


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Plot a POSPE system time series from one or more output directories, including restart segments."
    )
    parser.add_argument("run_id", help="Run number N for output_N.txt")
    parser.add_argument(
        "--output-dir",
        dest="output_dirs",
        action="append",
        required=True,
        help="Output directory to scan. Pass this multiple times in run order: original, restart, restart2, ...",
    )
    parser.add_argument("--donor", type=int, default=2, choices=[1, 2], help="Which inner body to treat as the donor.")
    parser.add_argument("--title", default=None, help="Optional custom figure title.")
    parser.add_argument(
        "--savebase",
        default=None,
        help="Output base path without suffix. Defaults to ./system_<run_id>_timeseries",
    )
    parser.add_argument(
        "--allow-nonmonotonic",
        action="store_true",
        help="Disable the monotonic time check after segment merge.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    savebase = args.savebase
    if savebase is None:
        savebase = Path.cwd() / f"system_{args.run_id}_timeseries"

    df = load_system_timeseries(args.run_id, args.output_dirs, strict=not args.allow_nonmonotonic)
    fig, _ = plot_system_timeseries(
        df,
        run_id=args.run_id,
        donor=args.donor,
        title=args.title,
        savebase=savebase,
    )
    plt.close(fig)

    print(f"Saved {Path(savebase).with_suffix('.png')}")
    print(f"Saved {Path(savebase).with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
