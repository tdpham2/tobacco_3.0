# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
"""
Characterization ("golden") tests for ToBaCCo 3.0.

These lock in the *current* observable behavior of the pipeline so that the
refactor toward an importable, filesystem-independent API can be shown to
preserve results. The committed goldens in tests/golden/output_cifs/ were
generated from the inputs in tests/fixtures/ by the unmodified pipeline.

Strategy: run the pipeline in an isolated temporary directory (so we never
touch the user's working-tree nodes/edges/output_cifs), then structurally
compare every produced CIF against its golden using tests/cif_compare.py,
which tolerates the date line and the position of the randomly-absorbed
residual charge (coords/bonds/cell are deterministic).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys

import pytest

from cif_compare import parse_cif, compare_cifs

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FIXTURES = os.path.join(HERE, "fixtures")
GOLDEN = os.path.join(HERE, "golden", "output_cifs")

# Source modules copied into the sandbox to run the CLI entry point.
_SRC_PY = [f for f in os.listdir(REPO) if f.endswith(".py")]


def _run_pipeline_in_sandbox(tmp_path):
    """Copy sources + fixtures into tmp_path and run `python tobacco.py`."""
    for f in _SRC_PY:
        shutil.copy(os.path.join(REPO, f), tmp_path)
    for d in ("templates", "nodes", "edges"):
        shutil.copytree(os.path.join(FIXTURES, d), os.path.join(tmp_path, d))
    os.mkdir(os.path.join(tmp_path, "output_cifs"))

    proc = subprocess.run(
        [sys.executable, "tobacco.py"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, f"tobacco.py failed:\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}"
    return os.path.join(tmp_path, "output_cifs")


def test_cli_reproduces_golden(tmp_path):
    out_dir = _run_pipeline_in_sandbox(str(tmp_path))

    produced = {f for f in os.listdir(out_dir) if f.endswith(".cif")}
    golden = {f for f in os.listdir(GOLDEN) if f.endswith(".cif")}
    assert produced == golden, (
        f"file set differs: only_produced={sorted(produced - golden)} "
        f"only_golden={sorted(golden - produced)}"
    )

    failures = []
    for name in sorted(golden):
        with open(os.path.join(GOLDEN, name)) as f:
            g = parse_cif(f.read())
        with open(os.path.join(out_dir, name)) as f:
            p = parse_cif(f.read())
        diffs = compare_cifs(g, p)
        if diffs:
            failures.append(f"{name}:\n  " + "\n  ".join(diffs))

    assert not failures, "golden mismatches:\n" + "\n".join(failures)
