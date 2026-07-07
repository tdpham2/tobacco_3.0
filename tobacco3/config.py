# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
#
# NEW FILE (2026-07-07): TobaccoConfig dataclass. Historically the ~25
# run-time options lived as module-level globals in configuration.py and were
# snapshotted into tobacco.py at import, so they could not vary per call. This
# gives callers an explicit, per-invocation config object (with the same field
# names and defaults) that generate_mof(...) applies around a single run.
"""Structured configuration for ToBaCCo runs."""
from __future__ import annotations

from dataclasses import dataclass, field, asdict, fields


def _default_symmetry_tol():
    return {2: 0.10, 3: 0.12, 4: 0.35, 5: 0.25, 6: 0.45,
            7: 0.35, 8: 0.40, 9: 0.60, 10: 0.60, 12: 0.60}


@dataclass
class TobaccoConfig:
    """All ToBaCCo run options. Defaults match the original configuration.py."""

    IGNORE_ALL_ERRORS: bool = False
    PRINT: bool = False
    CONNECTION_SITE_BOND_LENGTH: float = 1.4
    WRITE_CHECK_FILES: bool = False
    WRITE_CIF: bool = True
    ALL_NODE_COMBINATIONS: bool = True
    USER_SPECIFIED_NODE_ASSIGNMENT: bool = False
    COMBINATORIAL_EDGE_ASSIGNMENT: bool = True
    CHARGES: bool = True
    SYMMETRY_TOL: dict = field(default_factory=_default_symmetry_tol)
    BOND_TOL: float = 5.0
    ORIENTATION_DEPENDENT_NODES: bool = False
    PLACE_EDGES_BETWEEN_CONNECTION_POINTS: bool = True
    RECORD_CALLBACK: bool = False
    OUTPUT_SCALING_DATA: bool = True
    FIX_UC: tuple = (0, 0, 0, 0, 0, 0)
    MIN_CELL_LENGTH: float = 5.0
    OPT_METHOD: str = 'L-BFGS-B'
    PRE_SCALE: float = 1.00
    SCALING_ITERATIONS: int = 1
    SINGLE_METAL_MOFS_ONLY: bool = True
    MOFS_ONLY: bool = True
    MERGE_CATENATED_NETS: bool = True
    RUN_PARALLEL: bool = False
    REMOVE_DUMMY_ATOMS: bool = True

    @classmethod
    def from_module(cls, module):
        """Build a config from a configuration-style module (back-compat)."""
        kwargs = {}
        for f in fields(cls):
            if hasattr(module, f.name):
                kwargs[f.name] = getattr(module, f.name)
        return cls(**kwargs)

    def as_dict(self):
        return asdict(self)
