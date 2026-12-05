#!/usr/bin/env bash

set -euo pipefail

SOURCES="gtfparse tests benchmarks"
PYTHON="${PYTHON:-python3}"
PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"

echo "Running ruff check..."
"${PYTHON_EXE}" -m ruff check $SOURCES

echo "Running ruff format check..."
"${PYTHON_EXE}" -m ruff format --check $SOURCES

echo "Running ty check..."
"${PYTHON_EXE}" -m ty check --error-on-warning --python "${PYTHON_EXE}" gtfparse

echo "All checks passed!"
