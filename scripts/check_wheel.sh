#!/usr/bin/env bash
# Install exactly the artifact under review. Never import from either source tree.
set -euo pipefail
if [[ $# != 1 || ! -f "$1" || "$1" != *.whl ]]; then
    echo "Usage: $0 path/to/gtfparse-*.whl" >&2
    exit 2
fi
fixture="$(cd "$(dirname "$0")/.." && pwd)/tests/data/gencode.head.gtf"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
"${PYTHON:-python3}" -I -m venv "$work/env"
python="$work/env/bin/python"
"$python" -I -m pip install --disable-pip-version-check "$1"
"$python" -I -m pip check
cd "$work"
"$python" -I - "$fixture" <<'PY'
import sys
from importlib.metadata import distribution
from pathlib import Path

import gtfparse

dist = distribution("gtfparse")
source = Path(gtfparse.__file__).resolve()
if not any(Path(str(item.locate())).resolve() == source for item in dist.files or ()):
    raise RuntimeError(f"{source} is not owned by the installed distribution")
if gtfparse.__version__ != dist.version:
    raise RuntimeError(f"Import reports {gtfparse.__version__}, metadata reports {dist.version}")

table = gtfparse.read_gtf(sys.argv[1])
if table["feature"].tolist().count("gene") != 2:
    raise RuntimeError("Unexpected feature counts in the packaged reader smoke test")
print(f"Verified {dist.name} {dist.version} at {source}")
PY
