"""A checkout on PYTHONPATH must not rescue an incomplete release artifact."""

import os
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]


def test_wheel_check_rejects_missing_import_package(tmp_path):
    name = "gtfparse"
    metadata = f"{name}-0.0.0.dist-info"
    wheel = tmp_path / f"{name}-0.0.0-py3-none-any.whl"
    with ZipFile(wheel, "w") as archive:
        archive.writestr(
            f"{metadata}/METADATA", f"Metadata-Version: 2.1\nName: {name}\nVersion: 0.0.0\n"
        )
        archive.writestr(
            f"{metadata}/WHEEL", "Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n"
        )
        archive.writestr(f"{metadata}/RECORD", "")

    result = subprocess.run(
        [ROOT / "scripts/check_wheel.sh", wheel],
        cwd=ROOT,
        env=dict(os.environ, PYTHON=sys.executable, PYTHONPATH=str(ROOT), PIP_NO_INDEX="1"),
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode != 0
    assert f"No module named '{name}'" in result.stderr, result.stdout + result.stderr
