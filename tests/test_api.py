# Copyright (C) 2026  (ToBaCCo modifications)
# Licensed under the GNU General Public License v3 (see LICENSE).
"""
Tests for the in-memory generate_mof() API:
  1. It produces the same structures as the golden CLI run.
  2. It touches the filesystem zero times (the headline capability).
"""
from __future__ import annotations

import os

import pytest

from cif_compare import parse_cif, compare_cifs

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURES = os.path.join(HERE, "fixtures")
GOLDEN = os.path.join(HERE, "golden", "output_cifs")


def _inputs():
    from tobacco3 import BuildingBlock, Template
    template = Template.from_cif(os.path.join(FIXTURES, "templates", "dmc.cif"))
    nodes = [BuildingBlock.from_cif(os.path.join(FIXTURES, "nodes", f))
             for f in sorted(os.listdir(os.path.join(FIXTURES, "nodes")))]
    edges = [BuildingBlock.from_cif(os.path.join(FIXTURES, "edges", f))
             for f in sorted(os.listdir(os.path.join(FIXTURES, "edges")))]
    return template, nodes, edges


def test_generate_mof_matches_golden():
    from tobacco3 import generate_mof
    template, nodes, edges = _inputs()

    results = generate_mof(template, nodes, edges)
    by_name = {r.cifname: r for r in results}

    golden = {f for f in os.listdir(GOLDEN) if f.endswith(".cif")}
    assert set(by_name) == golden, (
        f"only_api={sorted(set(by_name) - golden)} "
        f"only_golden={sorted(golden - set(by_name))}"
    )

    failures = []
    for name in sorted(golden):
        with open(os.path.join(GOLDEN, name)) as f:
            g = parse_cif(f.read())
        p = parse_cif(by_name[name].cif_text)
        diffs = compare_cifs(g, p)
        if diffs:
            failures.append(f"{name}:\n  " + "\n  ".join(diffs))
    assert not failures, "golden mismatches:\n" + "\n".join(failures)


def test_generate_mof_writes_no_files(tmp_path, monkeypatch):
    """Run from an empty scratch dir with in-memory inputs; assert it stays empty."""
    from tobacco3 import generate_mof, BuildingBlock, Template

    # Load input text BEFORE chdir, then hand objects to the API.
    template, nodes, edges = _inputs()

    monkeypatch.chdir(tmp_path)
    before = set(os.listdir(tmp_path))

    results = generate_mof(template, nodes, edges)

    after = set(os.listdir(tmp_path))
    assert before == after == set(), f"filesystem was touched: {after}"
    assert results, "expected at least one structure"
    assert all(r.cif_text for r in results)
