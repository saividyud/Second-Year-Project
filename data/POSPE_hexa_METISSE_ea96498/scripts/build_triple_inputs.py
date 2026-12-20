#!/usr/bin/env python3
"""Build POSPE `triple.inN` case files from a CSV table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re


PARAM_FIELDS = [
    ("m1", ("m1",)),
    ("m2", ("m2",)),
    ("m3", ("m3",)),
    ("R1(Rsun)", ("r1_rsun", "r1")),
    ("R2(Rsun)", ("r2_rsun", "r2")),
    ("Spin1P(day)", ("spin1_period_day", "spin1_day", "spin1")),
    ("Spin2P(day)", ("spin2_period_day", "spin2_day", "spin2")),
    ("beta(s_O_deg)", ("beta_deg", "beta")),
    ("beta2(s_O_deg)", ("beta2_deg", "beta2")),
    ("gamma(s_O_deg)", ("gamma_deg", "gamma")),
    ("gamma2(s_O_deg)", ("gamma2_deg", "gamma2")),
    ("a1", ("a1_au", "a1")),
    ("a2", ("a2_au", "a2")),
    ("e1", ("e1",)),
    ("e2", ("e2",)),
    ("g1(deg)", ("g1_deg", "g1")),
    ("g2(deg)", ("g2_deg", "g2")),
    ("i(deg)", ("i_deg", "i")),
    ("t_i(yr)", ("t_i_yr", "t_i")),
    ("age(Myr)", ("age_myr", "t_f_myr", "t_f")),
    ("idum", ("idum",)),
]

FLAG_FIELDS = [
    ("quadrupole_on", "__QUADRUPOLE(0_yes_1_no)___ :::"),
    ("octupole_on", "__OCTUPOLE(0_yes_1_no)___ :::"),
    ("hexadecapole_on", "__HEXADECAPOLE(0_yes_1_no)___ :::"),
    ("gr_on", "__GR(0_yes_1_no)___ :::"),
    ("tf_on", "__TF(0_yes_1_no)___ :::"),
    ("ml1_on", "__ML1(0_yes_1_no)___ :::"),
    ("mb1_on", "__MB1(0_yes_1_no)___ :::"),
    ("ml2_on", "__ML2(0_yes_1_no)___ :::"),
    ("mb2_on", "__MB2(0_yes_1_no)___ :::"),
    ("ml3_on", "__ML3(0_yes_1_no)___ :::"),
    ("sse1_on", "__SSE1(0_yes_1_no)___ :::"),
    ("sse2_on", "__SSE2(0_yes_1_no)___ :::"),
    ("sse3_on", "__SSE3(0_yes_1_no)___ :::"),
    ("kicks_on", "__Kicks(0_yes_1_no)___ :::"),
    ("tmsmyr_on", "__tMSMyr(0_yes_1_no)___ :::"),
]

DEFAULTS = {
    "quadrupole_on": "true",
    "octupole_on": "true",
    "hexadecapole_on": "false",
    "gr_on": "true",
    "tf_on": "false",
    "ml1_on": "false",
    "mb1_on": "false",
    "ml2_on": "false",
    "mb2_on": "false",
    "ml3_on": "false",
    "sse1_on": "false",
    "sse2_on": "false",
    "sse3_on": "false",
    "kicks_on": "false",
    "tmsmyr_on": "true",
    "eps": "1e-12",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create POSPE case folders with triple.in1 files from a CSV table.",
    )
    parser.add_argument("table", type=Path, help="CSV file with one case per row")
    parser.add_argument("output_dir", type=Path, help="Directory to write case folders into")
    parser.add_argument(
        "--prefix",
        default="case",
        help="Fallback case name prefix when the CSV has no `name` column",
    )
    parser.add_argument(
        "--index",
        type=int,
        default=1,
        help="Write triple.inN with this index inside each generated case directory",
    )
    parser.add_argument(
        "--flat",
        action="store_true",
        help="Write a flat directory of triple.in1, triple.in2, ... instead of per-case folders.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Optional CSV manifest path. Defaults to <output_dir>/manifest.csv for flat layout.",
    )
    return parser.parse_args()


def normalize_bool_to_flag(value: str) -> str:
    text = value.strip().lower()
    if text in {"1", "no", "false", "off", "n"}:
        return "1"
    if text in {"0", "yes", "true", "on", "y"}:
        return "0"
    raise ValueError(
        f"Could not parse boolean-like flag value `{value}`. "
        "Use true/false, on/off, yes/no, or 0/1.",
    )


def require_any(row: dict[str, str], keys: tuple[str, ...]) -> str:
    for key in keys:
        value = row.get(key, "").strip()
        if value != "":
            return value
    joined = ", ".join(f"`{key}`" for key in keys)
    raise ValueError(f"Missing required column. Expected one of: {joined}")


def safe_name(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", text.strip())
    return cleaned.strip("._-") or "case"


def render_case(row: dict[str, str]) -> str:
    param_values = [require_any(row, keys) for _, keys in PARAM_FIELDS]
    lines = [
        "#########################################################################",
        "## POSPE case file generated from a CSV parameter table                ##",
        "#########################################################################",
        "",
        "__m1_______m2___________m3________R1(Rsun)____R2(Rsun)____Spin1P(day)__Spin2P(day)___beta(s_O_deg)__beta2(s_O_deg)__gamma(s_O_deg)__gamma2(s_O_deg)__a1______a2____e1____e2____g1(deg)__g2(deg)__i(deg)__t_i(yr)__age(Myr)__idum___ :::",
        "",
        "  ".join(param_values),
        "",
    ]
    for field, header in FLAG_FIELDS:
        flag_value = normalize_bool_to_flag(row.get(field, DEFAULTS[field]))
        lines.extend([header, flag_value, ""])
    lines.extend(["__eps___ :::", row.get("eps", DEFAULTS["eps"]).strip() or DEFAULTS["eps"]])
    return "\n".join(lines) + "\n"


def main() -> None:
    args = parse_args()
    if args.index < 1:
        raise SystemExit("--index must be >= 1")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with args.table.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit("Input table has no header row.")
        rows = list(reader)
    if not rows:
        raise SystemExit("Input table is empty.")

    manifest_rows: list[dict[str, str | int]] = []
    for idx, row in enumerate(rows, start=1):
        name = safe_name(row.get("name", "").strip() or f"{args.prefix}_{idx:03d}")
        text = render_case(row)
        if args.flat:
            target = args.output_dir / f"triple.in{idx}"
            manifest_rows.append(
                {
                    "index": idx,
                    "name": name,
                    "channel": row.get("channel", "").strip(),
                }
            )
        else:
            case_dir = args.output_dir / name
            case_dir.mkdir(parents=True, exist_ok=True)
            target = case_dir / f"triple.in{args.index}"
        target.write_text(text, encoding="ascii")
        print(target)

    if args.flat:
        manifest_path = args.manifest or (args.output_dir / "manifest.csv")
        with manifest_path.open("w", newline="", encoding="ascii") as handle:
            writer = csv.DictWriter(handle, fieldnames=["index", "name", "channel"])
            writer.writeheader()
            writer.writerows(manifest_rows)
        print(manifest_path)


if __name__ == "__main__":
    main()
