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

mkdir -p test_outputs

for mass in 1 5 20; do
  echo "Running mass ${mass} Msun"
  "${HELPER}" "${mass}" > "test_outputs/output_${mass}.txt"
done

echo "Wrote test outputs to $(pwd)/test_outputs"
