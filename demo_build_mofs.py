#!/usr/bin/env python
# Copyright (C) 2026  (ToBaCCo modifications)
# Licensed under the GNU General Public License v3 (see LICENSE).
"""
Demo: build MOFs with the in-memory ToBaCCo API.

Run from anywhere (the API does not need the templates/ nodes/ edges/ working
directory layout):

    python demo_build_mofs.py                 # uses bundled test fixtures
    python demo_build_mofs.py --write out     # also write CIFs to ./out
    python demo_build_mofs.py \
        --template templates/dmc.cif \
        --nodes nodes/4c_1Zn_Ch.cif nodes/triazole.cif \
        --edges edges/ntn_edge.cif                # custom inputs

It demonstrates:
  1. Loading building blocks / templates as objects (from .cif paths).
  2. Generating MOFs fully in memory (no files written unless you ask).
  3. Inspecting structured MofResult output (cell, atom count, charge, bonds).
  4. Passing a per-call TobaccoConfig.
  5. Optionally persisting selected results to disk.
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings

# Keep the demo output clean (numpy/networkx/scipy emit deprecation chatter).
warnings.filterwarnings("ignore")

# Make the demo importable no matter the current directory.
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from tobacco3 import generate_mof, BuildingBlock, Template
from tobacco3 import TobaccoConfig

FIXTURES = os.path.join(HERE, "tests", "fixtures")


def _default_inputs():
    """Bundled inputs known to produce structures (used by the test suite)."""
    template = os.path.join(FIXTURES, "templates", "dmc.cif")
    nodes = [
        os.path.join(FIXTURES, "nodes", "4c_1Zn_Ch.cif"),
        os.path.join(FIXTURES, "nodes", "triazole.cif"),
    ]
    edges = [
        os.path.join(FIXTURES, "edges", "ntn_edge.cif"),
        os.path.join(FIXTURES, "edges", "oxalic_edge.cif"),
        os.path.join(FIXTURES, "edges", "squOxa_ch.cif"),
    ]
    return template, nodes, edges


def _banner(text):
    print("\n" + "=" * 78)
    print(text)
    print("=" * 78)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--template", help="Path to a template .cif")
    parser.add_argument("--nodes", nargs="+", help="Paths to node .cif files")
    parser.add_argument("--edges", nargs="+", help="Paths to edge .cif files")
    parser.add_argument("--write", metavar="DIR",
                        help="If set, write every produced CIF into DIR")
    parser.add_argument("--verbose", action="store_true",
                        help="Show the pipeline's own (very chatty) output")
    args = parser.parse_args(argv)

    # ---- 1. Resolve inputs -------------------------------------------------
    if args.template or args.nodes or args.edges:
        if not (args.template and args.nodes and args.edges):
            parser.error("provide all of --template, --nodes and --edges together")
        template_path, node_paths, edge_paths = args.template, args.nodes, args.edges
    else:
        template_path, node_paths, edge_paths = _default_inputs()
        print("No inputs given; using bundled test fixtures.")

    _banner("INPUTS")
    print("template :", template_path)
    print("nodes    :", ", ".join(os.path.basename(n) for n in node_paths))
    print("edges    :", ", ".join(os.path.basename(e) for e in edge_paths))

    # Load as structured objects (equivalently, you could pass the paths
    # straight to generate_mof; both are accepted).
    template = Template.from_cif(template_path)
    nodes = [BuildingBlock.from_cif(p) for p in node_paths]
    edges = [BuildingBlock.from_cif(p) for p in edge_paths]

    # ---- 2. Configure the run ---------------------------------------------
    cfg = TobaccoConfig()
    cfg.CHARGES = True                 # keep charge assignment on
    cfg.MERGE_CATENATED_NETS = True    # merge catenated nets in memory

    # ---- 3. Generate (fully in memory) ------------------------------------
    _banner("GENERATING (in memory, no files written)")
    cwd_before = set(os.listdir("."))
    results = generate_mof(template, nodes, edges, config=cfg, quiet=not args.verbose)
    cwd_after = set(os.listdir("."))

    touched = cwd_after - cwd_before
    print(f"produced {len(results)} structure(s)")
    print("files created in cwd during generation:",
          sorted(touched) if touched else "none (confirmed in-memory)")

    # ---- 4. Inspect structured results ------------------------------------
    _banner("RESULTS")
    header = f"{'#':>2}  {'atoms':>5}  {'net_q':>7}  {'bond_ok':>7}  cifname"
    print(header)
    print("-" * len(header))
    for i, r in enumerate(results, 1):
        print(f"{i:>2}  {r.n_atoms:>5}  {r.net_charge:>7.3f}  "
              f"{str(r.bond_check_passed):>7}  {r.cifname}")

    n_ok = sum(1 for r in results if r.bond_check_passed)
    print(f"\n{n_ok}/{len(results)} passed the X-X bond check.")

    # Show a snippet of one structure's CIF text (held in memory).
    if results:
        sample = next((r for r in results if r.bond_check_passed), results[0])
        _banner(f"SAMPLE CIF (first 18 lines of {sample.cifname})")
        print("\n".join(sample.cif_text.splitlines()[:18]))
        a, b, c, al, be, ga = sample.cell
        print(f"\ncell: a={a:.4f} b={b:.4f} c={c:.4f} "
              f"alpha={al:.3f} beta={be:.3f} gamma={ga:.3f}")

    # ---- 5. Optionally persist --------------------------------------------
    if args.write:
        _banner(f"WRITING {len(results)} CIF(s) -> {args.write}/")
        for r in results:
            path = r.write(args.write)
            print("wrote", path)

    return 0 if results else 1


if __name__ == "__main__":
    raise SystemExit(main())
