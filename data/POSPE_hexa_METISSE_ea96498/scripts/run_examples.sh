#!/bin/bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

./scripts/run_case.sh examples/minimal_non_sse 1
./scripts/run_case.sh examples/minimal_sse 1

