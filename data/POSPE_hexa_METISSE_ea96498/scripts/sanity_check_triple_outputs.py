#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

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


def col(data: np.ndarray, name: str) -> np.ndarray:
    return data[:, COLUMNS.index(name)]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Sanity-check OSPE hexa output tables.")
    parser.add_argument("paths", nargs="+", type=Path, help="Output files or directories to scan.")
    parser.add_argument("--csv", type=Path, default=None, help="Optional summary CSV path.")
    return parser.parse_args()


def iter_output_files(paths: list[Path]) -> list[Path]:
    files: list[Path] = []
    for path in paths:
        if path.is_dir():
            files.extend(sorted(path.glob("*_output_*.txt")))
        else:
            files.append(path)
    return [path for path in files if not path.name.startswith("._")]


def summarize(path: Path) -> dict[str, object]:
    data = np.loadtxt(path, ndmin=2)
    t = col(data, "t")
    e1 = col(data, "e1")
    e2 = col(data, "e2")
    a1 = col(data, "a1")
    a2 = col(data, "a2")
    rperi = a1 * (1.0 - e1)
    r2 = col(data, "R2")
    compact_hits = np.where((col(data, "type2").astype(int) >= 10) | (r2 < 1.0e-4))[0]
    compact_time_myr = ""
    post_compact_myr = ""
    if compact_hits.size:
        compact_time_myr = float(t[compact_hits[0]] / 1.0e6)
        post_compact_myr = float((t[-1] - t[compact_hits[0]]) / 1.0e6)

    checks = {
        "finite": bool(np.isfinite(data).all()),
        "monotonic_time": bool(np.all(np.diff(t) >= 0.0)),
        "positive_masses": bool(np.all(col(data, "m1") > 0.0) and np.all(col(data, "m2") > 0.0) and np.all(col(data, "m3") > 0.0)),
        "positive_radii": bool(np.all(col(data, "R1") > 0.0) and np.all(col(data, "R2") > 0.0)),
        "positive_axes": bool(np.all(a1 > 0.0) and np.all(a2 > 0.0)),
        "bound_eccentricities": bool(np.all((e1 >= 0.0) & (e1 < 1.0)) and np.all((e2 >= 0.0) & (e2 < 1.0))),
        "pericenter_exceeds_R2": bool(np.all(rperi > r2)),
    }
    status = "PASS" if all(checks.values()) else "FAIL"

    return {
        "path": str(path),
        "status": status,
        **checks,
        "rows": data.shape[0],
        "final_sur": float(col(data, "sur")[-1]),
        "final_time_myr": float(t[-1] / 1.0e6),
        "compact_time_myr": compact_time_myr,
        "post_compact_myr": post_compact_myr,
        "final_type2": int(col(data, "type2")[-1]),
        "final_R2_au": float(r2[-1]),
        "final_m2_msun": float(col(data, "m2")[-1]),
        "final_a1_au": float(a1[-1]),
        "final_a2_au": float(a2[-1]),
        "max_e1": float(np.max(e1)),
        "min_rperi_over_R2": float(np.min(rperi / r2)),
    }


def main() -> None:
    args = parse_args()
    rows = [summarize(path) for path in iter_output_files(args.paths)]
    if not rows:
        raise SystemExit("no output files found")

    fields = list(rows[0].keys())
    if args.csv is not None:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    for row in rows:
        print(
            f"{row['status']} {row['path']} "
            f"t_final={row['final_time_myr']:.6g} Myr "
            f"type2={row['final_type2']} "
            f"post_compact={row['post_compact_myr']}"
        )

    if any(row["status"] != "PASS" for row in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
