#!/bin/bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <case-directory> <N>"
  exit 1
fi

CASE_DIR="$1"
CASE_NUM="$2"

if [ ! -d "$CASE_DIR" ]; then
  echo "Case directory does not exist: $CASE_DIR" >&2
  exit 1
fi

if [ ! -x ./octupole ]; then
  echo "Executable ./octupole not found. Build it first with: make CC=clang" >&2
  exit 1
fi

./octupole "$CASE_DIR/" "$CASE_NUM" > "$CASE_DIR/output_${CASE_NUM}.txt" 2> "$CASE_DIR/diagnostics_${CASE_NUM}.txt"
echo "Wrote $CASE_DIR/output_${CASE_NUM}.txt and $CASE_DIR/diagnostics_${CASE_NUM}.txt"
