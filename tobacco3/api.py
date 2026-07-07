# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
#
# NEW FILE (2026-07-07): importable, filesystem-independent entry point.
# generate_mof(...) drives the existing pipeline (tobacco.run_template) with
# in-memory CIF sources/sinks and a per-call TobaccoConfig, and returns the
# produced structures as MofResult objects instead of writing to ./output_cifs.
"""
Programmatic ToBaCCo API.

Example (no filesystem required)::

    from api import generate_mof, BuildingBlock, Template

    results = generate_mof(
        template="dmc.cif",                 # path OR Template OR raw text via .from_*
        nodes=["4c_1Zn_Ch.cif", "triazole.cif"],
        edges=["ntn_edge.cif"],
    )
    for r in results:
        print(r.cifname, r.bond_check_passed)
        r.write("out")                      # optional: persist to disk

Inputs may be given as:
  * a filesystem path to a .cif file,
  * a BuildingBlock / Template object (structured input), or
  * (Template only) the template name already present in a provided source.

No raw-CIF-text positional API is offered by design; use BuildingBlock.from_text
explicitly if you really have text in hand.
"""
from __future__ import annotations

import contextlib
import io
import os
from dataclasses import dataclass, field

from . import configuration  # noqa: F401  (ensures back-compat module import path works)
from . import tobacco
from .config import TobaccoConfig
from .cif_io import MemCifSource, MemCifSink, use_io
from .write_cifs import cif_read_text


# --------------------------------------------------------------------------- #
# Lightweight structured inputs
# --------------------------------------------------------------------------- #
@dataclass
class BuildingBlock:
    """A node or edge building block, identified by name and carrying CIF text.

    Structured construction is supported, but because the numerical core parses
    CIF text, the canonical carrier here is the CIF text plus an identity name.
    Use `from_cif` for paths and `from_text` for in-hand text.
    """
    name: str
    cif_text: str

    @classmethod
    def from_cif(cls, path, name=None):
        with open(path, "r") as fh:
            return cls(name or os.path.basename(path), fh.read())

    @classmethod
    def from_text(cls, name, text):
        return cls(name, text)


@dataclass
class Template:
    """A topology template, identified by name and carrying CIF text."""
    name: str
    cif_text: str

    @classmethod
    def from_cif(cls, path, name=None):
        with open(path, "r") as fh:
            return cls(name or os.path.basename(path), fh.read())

    @classmethod
    def from_text(cls, name, text):
        return cls(name, text)


@dataclass
class MofResult:
    """A generated MOF structure, held in memory."""
    cifname: str
    cif_text: str
    cell: tuple = None           # (a,b,c,alpha,beta,gamma)
    n_atoms: int = 0
    net_charge: float = 0.0
    bond_check_passed: bool = True

    def write(self, out_dir="."):
        os.makedirs(out_dir, exist_ok=True)
        path = os.path.join(out_dir, self.cifname)
        with open(path, "w") as fh:
            fh.write(self.cif_text)
        return path


# --------------------------------------------------------------------------- #
# Config application
# --------------------------------------------------------------------------- #
# tobacco.run_template reads these options as tobacco-module globals (snapshotted
# from configuration.py at import). To honor a per-call TobaccoConfig without
# rewriting run_template, we temporarily overwrite those globals and restore them.
_CONFIG_FIELDS = [f for f in vars(TobaccoConfig()).keys()]


@contextlib.contextmanager
def _apply_config(cfg: TobaccoConfig):
    saved = {}
    try:
        for name in _CONFIG_FIELDS:
            if hasattr(tobacco, name):
                saved[name] = getattr(tobacco, name)
                setattr(tobacco, name, getattr(cfg, name))
        yield
    finally:
        for name, val in saved.items():
            setattr(tobacco, name, val)


def _coerce_bb(item, kind):
    """Turn a path/str/BuildingBlock into (name, text)."""
    if isinstance(item, BuildingBlock):
        return item.name, item.cif_text
    if isinstance(item, str):
        # treat as a path
        bb = BuildingBlock.from_cif(item)
        return bb.name, bb.cif_text
    raise TypeError(f"unsupported {kind} input: {type(item)!r}")


def _coerce_template(item):
    if isinstance(item, Template):
        return item.name, item.cif_text
    if isinstance(item, str):
        t = Template.from_cif(item)
        return t.name, t.cif_text
    raise TypeError(f"unsupported template input: {type(item)!r}")


# --------------------------------------------------------------------------- #
# Public entry point
# --------------------------------------------------------------------------- #
def generate_mof(template, nodes, edges, config: TobaccoConfig = None, quiet=True):
    """Generate MOF structures fully in memory.

    Parameters
    ----------
    template : path | Template
        The topology template.
    nodes, edges : iterable of (path | BuildingBlock)
        Node and edge building blocks.
    config : TobaccoConfig, optional
        Run options; defaults to TobaccoConfig().
    quiet : bool, default True
        Suppress the pipeline's verbose stdout (60+ prints). Set False to see it.

    Returns
    -------
    list[MofResult]
        One entry per produced structure. No files are written.
    """
    cfg = config or TobaccoConfig()

    tname, ttext = _coerce_template(template)
    node_map = dict(_coerce_bb(n, "node") for n in nodes)
    edge_map = dict(_coerce_bb(e, "edge") for e in edges)

    source = MemCifSource({
        "templates": {tname: ttext},
        "nodes": node_map,
        "edges": edge_map,
    })
    sink = MemCifSink()

    _silence = contextlib.redirect_stdout(io.StringIO()) if quiet else contextlib.nullcontext()
    with use_io(source, sink), _apply_config(cfg), _silence:
        tobacco.run_template(tname)

    results = []
    for cifname, text in sorted(sink.outputs().items()):
        elems, names, ccoords, fcoords, charges, bonds, cell, _uc = cif_read_text(
            text, charges=cfg.CHARGES
        )
        results.append(MofResult(
            cifname=cifname,
            cif_text=text,
            cell=cell,
            n_atoms=len(names),
            net_charge=float(sum(charges)) if cfg.CHARGES else 0.0,
            bond_check_passed="BOND_CHECK_FAILED" not in cifname,
        ))
    return results
