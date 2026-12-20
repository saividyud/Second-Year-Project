#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path


DEFAULT_MASSES = (1.0, 5.0, 20.0, 40.0, 70.0, 100.0)
MIST_SOLAR_Z = 0.0142857
MIST_METAL_POOR_Z = 0.00451753
MIST_SUPER_SOLAR_Z = (0.0254039, 0.0451753)
EXTERNAL_OUTDIR = Path("/Volumes/Crucial X9/POSPE_hexa_METISSE_student_examples")
EXTERNAL_HYDROGEN_DIR = Path(
    "/Volumes/Crucial X9/POSPE_hexa_METISSE_grids/MIST_v1_multiZ/Hydrogen"
)


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    default_outdir = (
        EXTERNAL_OUTDIR if EXTERNAL_OUTDIR.parent.exists() else root / "outputs" / "metisse_student_grid"
    )
    parser = argparse.ArgumentParser(
        description=(
            "Generate student-facing SSE vs METISSE comparison figures for "
            "1-100 Msun at MIST solar, metal-poor, and optional super-solar metallicity."
        )
    )
    parser.add_argument(
        "--mass",
        action="append",
        type=float,
        help="Initial mass in Msun. Repeat to override the default grid.",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=default_outdir,
        help="Output directory for generated CSV/PDF/PNG products.",
    )
    parser.add_argument(
        "--metisse-hydrogen-dir",
        type=Path,
        default=None,
        help=(
            "Directory containing METISSE-compatible hydrogen tracks. "
            "Defaults to METISSE_BRIDGE_HYDROGEN_DIR if set, otherwise the "
            "standard external SSD path when mounted."
        ),
    )
    parser.add_argument(
        "--include-super-solar",
        action="store_true",
        help=(
            "Also compare the downloaded MIST [Fe/H]=+0.25 and +0.50 grids "
            f"(Z={MIST_SUPER_SOLAR_Z[0]:g}, {MIST_SUPER_SOLAR_Z[1]:g})."
        ),
    )
    parser.add_argument(
        "--max-time-myr",
        type=float,
        default=None,
        help="Optional x-axis limit passed through to the comparison helper.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands without executing them.",
    )
    return parser.parse_args()


def mass_label(mass: float) -> str:
    return f"{mass:g}".replace(".", "p")


def run(cmd: list[str], *, dry_run: bool) -> None:
    print(" ".join(cmd))
    if not dry_run:
        subprocess.run(cmd, check=True)


def main() -> None:
    args = parse_args()
    root = Path(__file__).resolve().parents[1]
    masses = args.mass if args.mass else list(DEFAULT_MASSES)
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    env_track_dir = os.environ.get("METISSE_BRIDGE_HYDROGEN_DIR")
    mist_h = (
        args.metisse_hydrogen_dir
        or (Path(env_track_dir) if env_track_dir else None)
        or (EXTERNAL_HYDROGEN_DIR if EXTERNAL_HYDROGEN_DIR.exists() else None)
    )
    if mist_h is None:
        raise FileNotFoundError(
            "Missing METISSE hydrogen track directory. "
            "Set METISSE_BRIDGE_HYDROGEN_DIR or pass --metisse-hydrogen-dir."
        )
    mist_h = mist_h.expanduser().resolve()
    if not mist_h.exists():
        raise FileNotFoundError(
            f"Missing MIST hydrogen track directory: {mist_h}. "
            "Set METISSE_BRIDGE_HYDROGEN_DIR or pass --metisse-hydrogen-dir."
        )

    configs = [
        ("sse_solar", "SSE", MIST_SOLAR_Z),
        ("metisse_solar", "METISSE", MIST_SOLAR_Z),
        ("sse_metalpoor", "SSE", MIST_METAL_POOR_Z),
        ("metisse_metalpoor", "METISSE", MIST_METAL_POOR_Z),
    ]
    if args.include_super_solar:
        for z in MIST_SUPER_SOLAR_Z:
            z_label = f"Z{z:g}".replace(".", "p")
            configs.extend(
                [
                    (f"sse_supersolar_{z_label}", "SSE", z),
                    (f"metisse_supersolar_{z_label}", "METISSE", z),
                ]
            )

    stem_suffix = "solar_metalpoor_supersolar" if args.include_super_solar else "solar_metalpoor"

    manifest_path = outdir / "manifest.csv"
    with manifest_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "mass_msun",
                "stem",
                "configs",
                "figure_png",
                "figure_pdf",
                "summary_csv",
            ]
        )

        for mass in masses:
            mass_dir = outdir / f"{mass_label(mass)}Msun"
            mass_dir.mkdir(parents=True, exist_ok=True)
            stem = f"single_star_sse_metisse_{mass_label(mass)}Msun_{stem_suffix}"
            cmd = [
                sys.executable,
                str(root / "scripts" / "compare_single_star_configs.py"),
                "--mass",
                f"{mass:g}",
            ]
            for label, engine, z in configs:
                cmd.extend(["--config", f"{label},{engine},{z}"])
            cmd.extend(
                [
                    "--metisse-hydrogen-dir",
                    str(mist_h),
                    "--outdir",
                    str(mass_dir),
                    "--stem",
                    stem,
                ]
            )
            if args.max_time_myr is not None:
                cmd.extend(["--max-time-myr", f"{args.max_time_myr:g}"])
            run(cmd, dry_run=args.dry_run)
            writer.writerow(
                [
                    f"{mass:g}",
                    stem,
                    ";".join(f"{label}:{engine}:Z={z:g}" for label, engine, z in configs),
                    mass_dir / f"{stem}.png",
                    mass_dir / f"{stem}.pdf",
                    mass_dir / f"{stem}_summary.csv",
                ]
            )

    print(f"Wrote manifest: {manifest_path}")


if __name__ == "__main__":
    main()
