#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/metisse_wrapper_test.XXXXXX")"
cleanup() {
  rm -rf "${TMP_ROOT}"
}
trap cleanup EXIT

TEST_BRIDGE="${TMP_ROOT}/bridge"
TEST_TRACKS="${TMP_ROOT}/Hydrogen tracks"
TEST_RUNTIME="${TMP_ROOT}/runtime"
mkdir -p "${TEST_BRIDGE}" "${TEST_TRACKS}" "${TEST_RUNTIME}"
cp "${SCRIPT_DIR}/run_sse_cl_metisse.sh" "${TEST_BRIDGE}/"

cat > "${TEST_BRIDGE}/sse_cl_metisse" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

grep -q '^write_error_to_file = \.true\.$' evolve_metisse.in
grep -q "METALLICITY_DIR = '.*Hydrogen_tracks'" evolve_metisse.in

printf '%s\n' '           2'
printf '%s\n' '   10.0000000'
printf '%s\n' '   20.0000000'
printf '%s\n' ' Tev(Myr)    type      Mo        Mt      log10(L)  log10(R) log10(Teff)  Mc        Menv      epoch      spin'
printf '%s\n' '    0.0000    1.0000    8.9960    8.9960    3.0000    0.5000    4.3000    0.0000  8.9960E+00      0.0000  1.0000E+03'
printf '%s\n' '   10.0000    2.0000    8.9960    8.9000    3.1000    0.6000    4.2000    1.0000  7.9000E+00      0.0000  9.0000E+02'
printf '%s\n' '   20.0000   13.0000    8.9960    1.4000  -10.0000   -4.8500    5.0000    1.4000  0.0000E+00     20.0000  1.0000E+00'

printf '%s\n' ' WARNING: Early end of file at phase, mass and id           4   8.9960000000000004                1 F' > fort.99
exit "${FAKE_HELPER_STATUS:-0}"
EOF
chmod +x "${TEST_BRIDGE}/sse_cl_metisse" "${TEST_BRIDGE}/run_sse_cl_metisse.sh"

run_wrapper() {
  local expected_status="$1"
  local stdout_file="$2"
  local stderr_file="$3"
  local status

  set +e
  TMPDIR="${TEST_RUNTIME}" \
    METISSE_BRIDGE_HYDROGEN_DIR="${TEST_TRACKS}" \
    FAKE_HELPER_STATUS="${expected_status}" \
    "${TEST_BRIDGE}/run_sse_cl_metisse.sh" 8.996 \
    > "${stdout_file}" 2> "${stderr_file}"
  status=$?
  set -e

  if [[ "${status}" -ne "${expected_status}" ]]; then
    echo "wrapper returned ${status}; expected ${expected_status}" >&2
    return 1
  fi
  if ! awk 'NR == 1 { exit !(NF == 1 && $1 ~ /^[0-9]+$/) }' "${stdout_file}"; then
    echo "wrapper stdout does not start with an integer" >&2
    return 1
  fi
  if grep -q 'WARNING: Early end of file' "${stdout_file}"; then
    echo "METISSE warning leaked into stdout" >&2
    return 1
  fi
  if ! grep -q 'WARNING: Early end of file' "${stderr_file}"; then
    echo "METISSE warning was not preserved on stderr" >&2
    return 1
  fi
  if find "${TEST_RUNTIME}" -maxdepth 1 -type d -name 'metisse_bridge.*' | grep -q .; then
    echo "wrapper left a temporary directory behind" >&2
    return 1
  fi
}

run_wrapper 0 "${TMP_ROOT}/success.stdout" "${TMP_ROOT}/success.stderr"
run_wrapper 17 "${TMP_ROOT}/failure.stdout" "${TMP_ROOT}/failure.stderr"

TMPDIR="${TEST_RUNTIME}" \
  METISSE_BRIDGE_HYDROGEN_DIR="${TEST_TRACKS}" \
  "${SCRIPT_DIR}/check_unit_contract.sh" \
  "${TEST_BRIDGE}/run_sse_cl_metisse.sh" 8.996 \
  > /dev/null 2> "${TMP_ROOT}/contract.stderr"

cat > "${TEST_BRIDGE}/contaminated_helper.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

printf '%s\n' ' WARNING: Early end of file at phase, mass and id           4   8.9960000000000004                1 F'
exec "$(dirname "${BASH_SOURCE[0]}")/run_sse_cl_metisse.sh" "$@"
EOF
chmod +x "${TEST_BRIDGE}/contaminated_helper.sh"

set +e
TMPDIR="${TEST_RUNTIME}" \
  METISSE_BRIDGE_HYDROGEN_DIR="${TEST_TRACKS}" \
  "${SCRIPT_DIR}/check_unit_contract.sh" \
  "${TEST_BRIDGE}/contaminated_helper.sh" 8.996 > /dev/null 2>&1
contaminated_status=$?
set -e
if [[ "${contaminated_status}" -eq 0 ]]; then
  echo "contract checker accepted warning-contaminated stdout" >&2
  exit 1
fi

echo "METISSE wrapper protocol test passed"
