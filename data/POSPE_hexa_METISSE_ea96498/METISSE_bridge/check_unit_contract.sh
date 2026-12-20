#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

HELPER="${1:-./run_sse_cl_metisse.sh}"
if [[ $# -gt 0 && -x "$1" ]]; then
  HELPER="$1"
  shift
else
  HELPER="./run_sse_cl_metisse.sh"
fi

if [[ $# -gt 0 ]]; then
  MASSES=("$@")
else
  MASSES=(1 5 20)
fi

if [[ ! -x "${HELPER}" ]]; then
  echo "helper is not executable: ${HELPER}" >&2
  exit 1
fi

TMPDIR_LOCAL="${TMPDIR:-/tmp}/ospe_unit_contract.$$"
mkdir -p "${TMPDIR_LOCAL}"
trap 'rm -rf "${TMPDIR_LOCAL}"' EXIT

echo "Checking helper: ${HELPER}"
echo

for MASS in "${MASSES[@]}"; do
  OUTFILE="${TMPDIR_LOCAL}/helper_${MASS}.txt"
  "${HELPER}" "${MASS}" > "${OUTFILE}"

  echo "== mass ${MASS} Msun =="
  awk '
    BEGIN {
      pi = 3.14159265358979323846
      rsun_au = 695500.0 * 6.68459e-9
      header = 0
      nbreaks = -1
      nprinted = 0
      nrows = 0
      type_changes = 0
      monotonic = 1
      valid = 1
    }
    NR == 1 {
      if (NF != 1 || $1 !~ /^[0-9]+$/) {
        print "STATUS: malformed discontinuity count"
        valid = 0
        next
      }
      nbreaks = int($1 + 0.5)
      next
    }
    header == 0 && nprinted < nbreaks {
      printed_break[++nprinted] = $1 + 0.0
      next
    }
    /Tev\(Myr\)/ {
      header = 1
      next
    }
    header == 1 && NF >= 11 {
      ++nrows
      t = $1 + 0.0
      kw = $2 + 0.0
      mo = $3 + 0.0
      mt = $4 + 0.0
      logl = $5 + 0.0
      logr = $6 + 0.0
      logteff = $7 + 0.0
      mc = $8 + 0.0
      menv = $9 + 0.0
      epoch = $10 + 0.0
      spin = $11 + 0.0

      if (nrows == 1) {
        f_t = t
        f_kw = kw
        f_mo = mo
        f_mt = mt
        f_logr = logr
        f_epoch = epoch
        f_spin = spin
      } else {
        if (t < prev_t) monotonic = 0
        if (kw != prev_kw) {
          ++type_changes
          computed_break[type_changes] = t
        }
      }

      l_t = t
      l_kw = kw
      l_mo = mo
      l_mt = mt
      l_logr = logr
      l_epoch = epoch
      l_spin = spin

      prev_t = t
      prev_kw = kw
    }
    END {
      print "rows:", nrows
      print "printed_breaks:", nbreaks, "computed_type_changes:", type_changes
      if (nbreaks != type_changes) {
        print "STATUS: break-count mismatch"
        valid = 0
      } else {
        print "STATUS: break-count match"
      }
      print "time_monotonic:", (monotonic ? "yes" : "no")
      if (!monotonic) valid = 0
      if (!header) {
        print "STATUS: missing table header"
        valid = 0
      }
      if (nrows == 0) {
        print "STATUS: no data rows"
        valid = 0
      }

      for (i = 1; i <= nbreaks && i <= type_changes; ++i) {
        diff = printed_break[i] - computed_break[i]
        if (diff < 0) diff = -diff
        printf("break[%d]_delta_Myr: %.6e\n", i, diff)
      }

      f_r_rsun = 10.0 ^ f_logr
      l_r_rsun = 10.0 ^ l_logr
      f_r_au = f_r_rsun * rsun_au
      l_r_au = l_r_rsun * rsun_au
      f_pday = (f_spin > 0.0 ? 2.0 * pi * 365.25 / f_spin : -1.0)
      l_pday = (l_spin > 0.0 ? 2.0 * pi * 365.25 / l_spin : -1.0)

      printf("first_row: time=%.4f Myr (%.4e yr) type=%.0f Mt=%.6f Msun R=%.6f Rsun (%.6e AU) epoch=%.4f Myr spin=%.6e rad/yr => P=%.6f d\n",
             f_t, f_t * 1.0e6, f_kw, f_mt, f_r_rsun, f_r_au, f_epoch, f_spin, f_pday)
      printf("last_row:  time=%.4f Myr (%.4e yr) type=%.0f Mt=%.6f Msun R=%.6f Rsun (%.6e AU) epoch=%.4f Myr spin=%.6e rad/yr => P=%.6f d\n",
             l_t, l_t * 1.0e6, l_kw, l_mt, l_r_rsun, l_r_au, l_epoch, l_spin, l_pday)
      printf("final_effective_age: %.4f Myr\n", l_t - l_epoch)
      if (!valid) exit 1
    }
  ' "${OUTFILE}"
  echo
done
