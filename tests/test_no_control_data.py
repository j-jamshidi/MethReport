"""No control cohort, real or converted, is tracked in this repository.

A cohort built from clinical samples is patient-derived data. It is held as
reference data on the analysis machine and passed in with --controls.
"""

import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

# Files that legitimately carry tabular data and are not controls.
ALLOWED_TABULAR = {"docs/direction_truth_table.tsv"}

# Every format load_user_controls accepts, plus pileup and provenance files.
CONTROL_SUFFIXES = (".tsv", ".txt", ".csv", ".xlsx", ".xls", ".provenance.json", ".bed",
                    ".bedmethyl")


def _tracked_files() -> list[str]:
    try:
        out = subprocess.run(
            ["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")
    return [line for line in out.stdout.splitlines() if line]


def test_no_tabular_data_is_tracked():
    offending = [
        f for f in _tracked_files()
        if f.lower().endswith(CONTROL_SUFFIXES) and f not in ALLOWED_TABULAR
    ]
    assert offending == [], f"control-like data files are tracked: {offending}"


def test_package_data_directory_holds_no_data():
    data_dir = ROOT / "methreport" / "data"
    present = {p.name for p in data_dir.iterdir() if p.is_file()}
    assert present <= {"__init__.py", "README.md"}, sorted(present)
