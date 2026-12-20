#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HELPER_BIN="${SCRIPT_DIR}/sse_cl_metisse"

Z_VALUE="${OSPE_STELLAR_Z:-0.02}"
H_DIR="${METISSE_BRIDGE_HYDROGEN_DIR:-}"
HE_DIR="${METISSE_BRIDGE_HELIUM_DIR:-}"
Z_ACCURACY_LIMIT="${METISSE_BRIDGE_Z_ACCURACY_LIMIT:-}"

if [[ -z "${H_DIR}" ]]; then
  echo "Set METISSE_BRIDGE_HYDROGEN_DIR to the Hydrogen track directory before running METISSE." >&2
  echo "Current OSPE_STELLAR_Z=${Z_VALUE}. METISSE_BRIDGE_HELIUM_DIR is optional." >&2
  exit 2
fi

TMPDIR_LOCAL="$(mktemp -d "${TMPDIR:-/tmp}/metisse_bridge.XXXXXX")"
cleanup() {
  rm -rf "${TMPDIR_LOCAL}"
}
trap cleanup EXIT

H_DIR_FOR_METISSE="${H_DIR}"
HE_DIR_FOR_METISSE="${HE_DIR}"
if [[ "${H_DIR}" =~ [[:space:]] ]]; then
  H_DIR_FOR_METISSE="${TMPDIR_LOCAL}/Hydrogen_tracks"
  ln -s "${H_DIR}" "${H_DIR_FOR_METISSE}"
fi
if [[ -n "${HE_DIR}" && "${HE_DIR}" =~ [[:space:]] ]]; then
  HE_DIR_FOR_METISSE="${TMPDIR_LOCAL}/Helium_tracks"
  ln -s "${HE_DIR}" "${HE_DIR_FOR_METISSE}"
fi

cat > "${TMPDIR_LOCAL}/evolve_metisse.in" <<EOF
&METISSE_input_controls

METALLICITY_DIR = '${H_DIR_FOR_METISSE}'

METALLICITY_DIR_HE = '${HE_DIR_FOR_METISSE}'

verbose = .false.
write_error_to_file = .true.
construct_postagb_track = .false.
$( if [[ -n "${Z_ACCURACY_LIMIT}" ]]; then printf "\nZ_accuracy_limit = %s\n" "${Z_ACCURACY_LIMIT}"; fi )

/
EOF

cd "${TMPDIR_LOCAL}"
set +e
"${HELPER_BIN}" "$@"
HELPER_STATUS=$?
set -e

if [[ -s fort.99 ]]; then
  cat fort.99 >&2
fi

exit "${HELPER_STATUS}"
