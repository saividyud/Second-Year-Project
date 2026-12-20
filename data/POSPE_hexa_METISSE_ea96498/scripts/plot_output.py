#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def should_use_log_time(t_myr: np.ndarray) -> bool:
    positive = t_myr[t_myr > 0]
    return positive.size > 1 and positive.max() >= 300.0


def log_time_lower_bound(t_myr: np.ndarray) -> float:
    positive = t_myr[np.isfinite(t_myr) & (t_myr > 0)]
    if positive.size == 0:
        return 1.0
    if positive.max() >= 300.0:
        if np.any(positive >= 2.0):
            return 2.0
        return float(positive.min())
    return float(positive.min())


def should_use_log_y(*series: np.ndarray, threshold: float = 10.0) -> bool:
    positive = []
    for values in series:
        arr = np.asarray(values)
        arr = arr[np.isfinite(arr) & (arr > 0)]
        if arr.size:
            positive.append(arr)
    if not positive:
        return False
    merged = np.concatenate(positive)
    return merged.max() / merged.min() >= threshold


def varies(values: np.ndarray, rel_tol: float = 1e-5) -> bool:
    arr = np.asarray(values)
    arr = arr[np.isfinite(arr)]
    if arr.size < 2:
        return False
    span = arr.max() - arr.min()
    scale = max(np.max(np.abs(arr)), 1.0)
    return span > rel_tol * scale


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot POSPE output table.")
    parser.add_argument("input", type=Path, help="Path to an output_N.txt-style POSPE output table")
    parser.add_argument("--out", type=Path, required=True, help="Output stem without suffix")
    args = parser.parse_args()

    data = np.loadtxt(args.input)
    t_myr = data[:, 1] / 1.0e6
    e1 = data[:, 2]
    e2 = data[:, 3]
    a1 = data[:, 6]
    i_mut = data[:, 7] + data[:, 8]
    beta = data[:, 12]
    m1 = data[:, 20]
    r1 = data[:, 21]
    m2 = data[:, 22]
    r2 = data[:, 23]
    a2 = data[:, 24]
    m3 = data[:, 25]
    beta2 = data[:, 31]
    gamma = data[:, 32]
    gamma2 = data[:, 33]
    use_log_time = should_use_log_time(t_myr)
    log_xmin = log_time_lower_bound(t_myr)

    panels = []
    if varies(i_mut):
        panels.append(("i_mut", lambda ax: ax.plot(t_myr, i_mut, color="#2358c8", lw=2.0), r"$i_{\rm mut}$ [deg]", False, None))
    if varies(e1) or varies(e2):
        def plot_e(ax):
            ax.plot(t_myr, 1.0 - e1, color="#d13a2f", lw=1.8, label="inner orbit: 1 - e1")
            ax.plot(t_myr, 1.0 - e2, color="#e69f00", lw=1.4, label="outer orbit: 1 - e2")
            ax.legend(frameon=False, fontsize=11, loc="best")
        panels.append(("ecc", plot_e, "1-e", True, None))
    if varies(a1) or varies(a2):
        def plot_a(ax):
            ax.plot(t_myr, a1, color="#1b9e77", lw=1.8, label="inner semimajor axis a1")
            ax.plot(t_myr, a2, color="#7570b3", lw=1.8, label="outer semimajor axis a2")
            ax.legend(frameon=False, fontsize=11, loc="best")
        panels.append(("a", plot_a, "semimajor axis [AU]", should_use_log_y(a1, a2), None))
    if varies(m1) or varies(m2) or varies(m3):
        def plot_m(ax):
            ax.plot(t_myr, m1, color="#000000", lw=1.7, label="inner primary mass m1")
            ax.plot(t_myr, m2, color="#d55e00", lw=1.7, label="evolving inner companion mass m2")
            ax.plot(t_myr, m3, color="#0072b2", lw=1.7, label="outer companion mass m3")
            ax.legend(frameon=False, fontsize=11, loc="best")
        panels.append(("m", plot_m, "mass [Msun]", should_use_log_y(m1, m2, m3), None))
    if varies(r1) or varies(r2):
        def plot_r(ax):
            ax.plot(t_myr, r1, color="#4daf4a", lw=1.7, label="inner primary radius R1")
            ax.plot(t_myr, r2, color="#984ea3", lw=1.7, label="evolving star radius R2")
            ax.legend(frameon=False, fontsize=11, loc="best")
        panels.append(("r", plot_r, "radius [AU]", should_use_log_y(r1, r2), None))
    if not panels:
        def plot_default(ax):
            ax.plot(t_myr, i_mut, color="#2358c8", lw=2.0)
        panels.append(("default", plot_default, r"$i_{\rm mut}$ [deg]", False, None))

    n_panels = len(panels)
    ncols = 2 if n_panels > 1 else 1
    nrows = (n_panels + ncols - 1) // ncols
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(6.0 * ncols, 3.3 * nrows + 0.6),
        sharex=True,
        squeeze=False,
        gridspec_kw={"hspace": 0.18, "wspace": 0.28},
    )

    flat_axes = list(axes.flat)
    for ax in flat_axes:
        ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=12)
        ax.grid(alpha=0.18, lw=0.6)

    for ax, (_, plotter, ylabel, use_log_y, _) in zip(flat_axes, panels):
        plotter(ax)
        ax.set_ylabel(ylabel, fontsize=16)
        if use_log_y:
            ax.set_yscale("log")
        if use_log_time:
            ax.set_xscale("log")
            ax.set_xlim(log_xmin, np.nanmax(t_myr))

    for ax in flat_axes[:n_panels]:
        ax.set_xlabel("time [Myr]", fontsize=16)

    for ax in flat_axes[n_panels:]:
        ax.set_visible(False)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out.with_suffix(".png"), dpi=240, bbox_inches="tight")
    fig.savefig(args.out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
