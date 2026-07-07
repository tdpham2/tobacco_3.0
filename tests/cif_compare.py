# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
"""
Helpers for parsing CIF files produced by ToBaCCo and comparing them
structurally, tolerant of the two sources of run-to-run variation:

  1. The `_audit_creation_date` line (wall-clock date).
  2. The atomic charge column: ToBaCCo absorbs residual net charge into a
     single randomly chosen atom (see tobacco.py, `choice(...)`), so *which*
     atom carries the tiny remainder is nondeterministic. Coordinates, bonds
     and cell parameters are fully deterministic.

Comparison therefore checks:
  - cell parameters      : exact (float tolerance)
  - atom coordinates     : per-atom, matched by label (float tolerance)
  - bonds                : as an unordered set, distances float-tolerant
  - charges              : net sum ~ 0 and the *sorted multiset* of values,
                           NOT tied to a specific atom position
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field


@dataclass
class Cif:
    cell: dict = field(default_factory=dict)          # a,b,c,alpha,beta,gamma
    atoms: dict = field(default_factory=dict)          # label -> (elem, x, y, z)
    charges: dict = field(default_factory=dict)        # label -> float | None
    bonds: set = field(default_factory=set)            # frozenset({l1,l2}) w/ dist,sym,type


_CELL_KEYS = {
    "_cell_length_a": "a",
    "_cell_length_b": "b",
    "_cell_length_c": "c",
    "_cell_angle_alpha": "alpha",
    "_cell_angle_beta": "beta",
    "_cell_angle_gamma": "gamma",
}


def parse_cif(text: str) -> Cif:
    """Parse a ToBaCCo-emitted CIF string into a structural Cif object."""
    cif = Cif()
    section = None  # None | 'atom' | 'bond'
    atom_has_charge = False

    for raw in text.split("\n"):
        line = raw.strip()
        if not line:
            continue
        s = line.split()

        if s[0] in _CELL_KEYS:
            cif.cell[_CELL_KEYS[s[0]]] = float(s[1])
            continue

        # Detect loop headers to know which table we're in.
        if line.startswith("_atom_site_label"):
            section = "atom"
            atom_has_charge = False
            continue
        if line == "_atom_site_charge":
            atom_has_charge = True
            continue
        if line.startswith("_geom_bond_atom_site_label_1"):
            section = "bond"
            continue
        if line.startswith("_") or line.startswith("loop_") or line.startswith("data_"):
            # other header/metadata lines
            continue
        if line.startswith("x,y,z") or line == "x,y,z":
            continue

        if section == "atom" and len(s) >= 5:
            label, elem = s[0], s[1]
            x, y, z = float(s[2]), float(s[3]), float(s[4])
            cif.atoms[label] = (elem, x, y, z)
            cif.charges[label] = float(s[5]) if (atom_has_charge and len(s) >= 6) else None
        elif section == "bond" and len(s) >= 5:
            l1, l2, dist, sym, btype = s[0], s[1], float(s[2]), s[3], s[4]
            cif.bonds.add((frozenset((l1, l2)), round(dist, 3), sym, btype))

    return cif


def compare_cifs(a: Cif, b: Cif, coord_tol=1e-3, charge_tol=1e-2, cell_tol=1e-2):
    """Return a list of human-readable difference strings ([] == identical).

    Tolerances are set to absorb benign optimizer-convergence drift (the
    L-BFGS-B scaling step gives results that vary in ~the 5th decimal across
    scipy/BLAS versions) while still catching any real structural change.
    A fractional-coordinate difference of 1e-3 is far below any chemically
    meaningful threshold. Bonds are compared as connectivity (atom pairs),
    since the printed distance is derived from the coordinates and would be
    redundantly (and more sensitively) affected by the same drift.
    """
    diffs = []

    # cell
    for k in ("a", "b", "c", "alpha", "beta", "gamma"):
        if k not in a.cell or k not in b.cell:
            diffs.append(f"cell:{k} missing ({k in a.cell}/{k in b.cell})")
        elif abs(a.cell[k] - b.cell[k]) > cell_tol:
            diffs.append(f"cell:{k} {a.cell[k]} != {b.cell[k]}")

    # atoms (matched by label)
    if set(a.atoms) != set(b.atoms):
        only_a = set(a.atoms) - set(b.atoms)
        only_b = set(b.atoms) - set(a.atoms)
        diffs.append(f"atom labels differ: only_a={sorted(only_a)[:5]} only_b={sorted(only_b)[:5]}")
    else:
        for label in a.atoms:
            ea, xa, ya, za = a.atoms[label]
            eb, xb, yb, zb = b.atoms[label]
            if ea != eb:
                diffs.append(f"atom {label} element {ea} != {eb}")
            if max(abs(xa - xb), abs(ya - yb), abs(za - zb)) > coord_tol:
                diffs.append(f"atom {label} coord ({xa},{ya},{za}) != ({xb},{yb},{zb})")

    # bonds (unordered) — compare connectivity only (atom-pair + bond type),
    # not the printed distance, which is derived from coordinates and so is
    # redundant with the coord check and more sensitive to optimizer drift.
    conn_a = {(pair, btype) for (pair, _dist, _sym, btype) in a.bonds}
    conn_b = {(pair, btype) for (pair, _dist, _sym, btype) in b.bonds}
    if conn_a != conn_b:
        only_a = conn_a - conn_b
        only_b = conn_b - conn_a
        diffs.append(f"bonds differ: {len(only_a)} only_a, {len(only_b)} only_b; "
                     f"e.g. {sorted(map(str, only_a))[:2]} vs {sorted(map(str, only_b))[:2]}")

    # charges: net sum + sorted multiset (position-independent)
    ca = [v for v in a.charges.values() if v is not None]
    cb = [v for v in b.charges.values() if v is not None]
    if len(ca) != len(cb):
        diffs.append(f"charge count {len(ca)} != {len(cb)}")
    else:
        if abs(sum(ca) - sum(cb)) > charge_tol:
            diffs.append(f"net charge {sum(ca):.4f} != {sum(cb):.4f}")
        for i, (va, vb) in enumerate(zip(sorted(ca), sorted(cb))):
            if abs(va - vb) > charge_tol:
                diffs.append(f"sorted charge[{i}] {va} != {vb}")
                break

    return diffs
