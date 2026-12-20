#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import subprocess
from pathlib import Path


def parse_helper_output(text: str) -> dict[str, object]:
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

    break_lines = lines[1:header_idx]
    data_lines = lines[header_idx + 1 :]
    rows = []
    for line in data_lines:
        parts = line.split()
        if len(parts) < 11:
            continue
        rows.append([float(x) for x in parts[:11]])
    if not rows:
        raise ValueError("helper produced no data rows")

    first = rows[0]
    last = rows[-1]
    return {
        "nbreaks": nbreaks,
        "printed_breaks": [float(x.split()[0]) for x in break_lines],
        "nrows": len(rows),
        "first_time_myr": first[0],
        "first_type": int(round(first[1])),
        "first_mass_msun": first[3],
        "first_logr": first[5],
        "last_time_myr": last[0],
        "last_type": int(round(last[1])),
        "last_mass_msun": last[3],
        "last_logr": last[5],
        "last_epoch_myr": last[9],
        "last_spin_rad_per_yr": last[10],
    }


def run_helper(helper: Path, mass: float) -> dict[str, object]:
    completed = subprocess.run(
        [str(helper), str(mass)],
        check=True,
        capture_output=True,
        text=True,
    )
    return parse_helper_output(completed.stdout)


def spin_to_period_days(spin: float) -> float:
    if spin <= 0.0:
        return math.nan
    return 2.0 * math.pi * 365.25 / spin


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare summary properties from the METISSE and SSE helper outputs."
    )
    parser.add_argument(
        "--metisse-helper",
        default="./run_sse_cl_metisse.sh",
        help="Path to the METISSE-backed helper wrapper.",
    )
    parser.add_argument(
        "--sse-helper",
        default="../SSE/sse_cl",
        help="Path to the original SSE helper.",
    )
    parser.add_argument(
        "masses",
        nargs="*",
        type=float,
        default=[0.5, 1.0, 5.0, 20.0, 60.0, 120.0],
        help="Initial masses in Msun.",
    )
    parser.add_argument(
        "--csv-out",
        default="comparison_summary.csv",
        help="CSV path for the comparison summary.",
    )
    args = parser.parse_args()

    metisse_helper = Path(args.metisse_helper).resolve()
    sse_helper = Path(args.sse_helper).resolve()
    rows: list[dict[str, object]] = []

    for mass in args.masses:
        metisse = run_helper(metisse_helper, mass)
        sse = run_helper(sse_helper, mass)
        row = {
            "mass_msun": mass,
            "metisse_nrows": metisse["nrows"],
            "sse_nrows": sse["nrows"],
            "metisse_breaks": metisse["nbreaks"],
            "sse_breaks": sse["nbreaks"],
            "metisse_last_type": metisse["last_type"],
            "sse_last_type": sse["last_type"],
            "metisse_last_mass_msun": metisse["last_mass_msun"],
            "sse_last_mass_msun": sse["last_mass_msun"],
            "metisse_last_radius_rsun": 10.0 ** float(metisse["last_logr"]),
            "sse_last_radius_rsun": 10.0 ** float(sse["last_logr"]),
            "metisse_last_epoch_myr": metisse["last_epoch_myr"],
            "sse_last_epoch_myr": sse["last_epoch_myr"],
            "metisse_last_spin_period_day": spin_to_period_days(
                float(metisse["last_spin_rad_per_yr"])
            ),
            "sse_last_spin_period_day": spin_to_period_days(
                float(sse["last_spin_rad_per_yr"])
            ),
        }
        row["delta_last_mass_msun"] = (
            float(row["metisse_last_mass_msun"]) - float(row["sse_last_mass_msun"])
        )
        row["delta_last_radius_rsun"] = (
            float(row["metisse_last_radius_rsun"]) - float(row["sse_last_radius_rsun"])
        )
        rows.append(row)

    fieldnames = list(rows[0].keys())
    csv_out = Path(args.csv_out)
    with csv_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(",".join(fieldnames))
    for row in rows:
        print(",".join(str(row[name]) for name in fieldnames))
    print(f"\nWrote {csv_out.resolve()}")


if __name__ == "__main__":
    main()
