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
import subprocess
import sys

import pytest

from cif_compare import parse_cif, compare_cifs

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FIXTURES = os.path.join(HERE, "fixtures")
GOLDEN = os.path.join(HERE, "golden", "output_cifs")


def _run_pipeline_in_sandbox(tmp_path):
    """Run the CLI (`python -m tobacco3.tobacco`) against the fixture inputs,
    writing to an isolated tmp output dir. The new --templates/--nodes/--edges/
    --out flags mean we no longer copy source files around; we invoke the
    installed/importable package directly."""
    out_dir = os.path.join(tmp_path, "output_cifs")
    os.mkdir(out_dir)

    env = dict(os.environ)
    # Ensure the package is importable when running from REPO without install.
    env["PYTHONPATH"] = REPO + os.pathsep + env.get("PYTHONPATH", "")

    proc = subprocess.run(
        [sys.executable, "-m", "tobacco3.tobacco",
         "--templates", os.path.join(FIXTURES, "templates"),
         "--nodes", os.path.join(FIXTURES, "nodes"),
         "--edges", os.path.join(FIXTURES, "edges"),
         "--out", out_dir],
        cwd=REPO,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, f"tobacco failed:\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}"
    return out_dir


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
