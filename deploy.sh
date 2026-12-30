#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --dry-run ) ]]; then
    echo "Usage: $0 [--dry-run]" >&2
    exit 2
fi

./lint.sh
./test.sh
mkdir -p dist
artifacts="$(mktemp -d dist/release.XXXXXXXX)"
"${PYTHON:-python3}" -m build --outdir "$artifacts"
wheel=("$artifacts"/*.whl)
sdist=("$artifacts"/*.tar.gz)
"${PYTHON:-python3}" -m twine check --strict "${wheel[@]}" "${sdist[@]}"
./scripts/check_wheel.sh "${wheel[@]}"

if [[ "${1:-}" == --dry-run ]]; then
    echo "Verified artifacts in $artifacts. Nothing uploaded."
    exit 0
fi
"${PYTHON:-python3}" -m twine upload --non-interactive "${wheel[@]}" "${sdist[@]}"
