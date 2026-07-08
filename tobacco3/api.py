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
class MofJob:
    """One independent MOF build: a template plus node/edge building blocks.

    Fields accept exactly what `generate_mof` accepts (a path, a
    Template/BuildingBlock object, or a name already present in a source).
    `label` is an optional identifier carried through to the batch results so a
    caller can tell which job produced which structures; it defaults to the
    template's basename.
    """
    template: object
    nodes: list
    edges: list
    config: "TobaccoConfig" = None
    label: str = None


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


# --------------------------------------------------------------------------- #
# Batch / parallel entry point
# --------------------------------------------------------------------------- #
@dataclass
class MofBatchResult:
    """Outcome of one MofJob in a batch: its label, the produced structures, and
    an error message if the build raised (empty results in that case)."""
    label: str
    results: list = field(default_factory=list)
    error: str = None

    @property
    def ok(self):
        return self.error is None


def _coerce_job(job):
    """Normalize a MofJob / tuple / dict into a MofJob whose inputs are all
    plain CIF text, so it is picklable and independent of the caller's cwd."""
    if isinstance(job, MofJob):
        template, nodes, edges = job.template, job.nodes, job.edges
        config, label = job.config, job.label
    elif isinstance(job, dict):
        template = job["template"]
        nodes, edges = job["nodes"], job["edges"]
        config, label = job.get("config"), job.get("label")
    elif isinstance(job, (tuple, list)):
        # (template, nodes, edges[, config[, label]])
        template, nodes, edges = job[0], job[1], job[2]
        config = job[3] if len(job) > 3 else None
        label = job[4] if len(job) > 4 else None
    else:
        raise TypeError(f"unsupported job input: {type(job)!r}")

    tname, ttext = _coerce_template(template)
    node_pairs = [_coerce_bb(n, "node") for n in nodes]
    edge_pairs = [_coerce_bb(e, "edge") for e in edges]
    return MofJob(
        template=Template(tname, ttext),
        nodes=[BuildingBlock(n, t) for n, t in node_pairs],
        edges=[BuildingBlock(n, t) for n, t in edge_pairs],
        config=config,
        label=label if label is not None else tname,
    )


def _run_job(job):
    """Top-level worker (must be importable/picklable for spawn). Runs one build
    and returns a MofBatchResult, converting exceptions into an error string so
    a single bad job never kills the batch."""
    try:
        results = generate_mof(job.template, job.nodes, job.edges,
                               config=job.config, quiet=True)
        return MofBatchResult(label=job.label, results=results)
    except Exception as exc:  # noqa: BLE001 - deliberately broad; isolate failures
        return MofBatchResult(label=job.label, results=[], error=repr(exc))


def generate_mofs(jobs, n_jobs=1, quiet=True):
    """Build many MOFs from independent jobs, optionally in parallel.

    Parameters
    ----------
    jobs : iterable
        Each item is a MofJob (or a (template, nodes, edges[, config[, label]])
        tuple, or a dict with those keys). Inputs may be paths,
        Template/BuildingBlock objects, or names in a source — exactly what
        `generate_mof` accepts.
    n_jobs : int, default 1
        Number of worker processes. 1 (default) -> run serially in this process
        (no pool, easiest to debug); None or 0 -> os.cpu_count() (use all CPUs);
        >1 -> a ProcessPoolExecutor with that many workers.
    quiet : bool, default True
        Kept for signature symmetry with generate_mof; each build is always run
        quietly in workers to keep parallel output legible.

    Returns
    -------
    list[MofBatchResult]
        One entry per input job, in the original job order. Each carries the
        job's label, its MofResult list, and an error string if it raised.
    """
    # Coerce everything to picklable text in the parent, and remember order.
    prepared = [_coerce_job(j) for j in jobs]
    if not prepared:
        return []

    if n_jobs in (None, 0):
        n_jobs = os.cpu_count() or 1

    if n_jobs == 1 or len(prepared) == 1:
        return [_run_job(job) for job in prepared]

    from concurrent.futures import ProcessPoolExecutor

    outcomes = [None] * len(prepared)
    with ProcessPoolExecutor(max_workers=n_jobs) as ex:
        futures = {ex.submit(_run_job, job): i for i, job in enumerate(prepared)}
        for fut in futures:
            i = futures[fut]
            try:
                outcomes[i] = fut.result()
            except Exception as exc:  # noqa: BLE001 - e.g. worker died / unpicklable
                outcomes[i] = MofBatchResult(
                    label=prepared[i].label, results=[], error=repr(exc))
    return outcomes
