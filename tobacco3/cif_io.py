# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
#
# NEW FILE (2026-07-07): I/O seam that decouples ToBaCCo from the working
# directory. Historically every building-block reader did
# `open(os.path.join(direc, cifname))` and every writer wrote into
# `output_cifs/`, forcing callers to `cd` into the repo and scrape results off
# disk. This module centralizes that single choke point behind pluggable
# `CifSource` / `CifSink` objects, so the pipeline can be driven entirely in
# memory (agent use) while the default behavior remains identical to before.
"""
Pluggable CIF input/output for ToBaCCo.

`SOURCE` answers "give me the text of building-block/template <cifname> in
category <direc>" and "list the entries in <direc>". `SINK` answers "store the
produced CIF <cifname>" plus the few disk round-trips the catenation-merge
step needs.

Both default to the filesystem (`DirCifSource` / `DirCifSink`) so existing
behavior and `python tobacco.py` are unchanged. Callers wanting an in-memory
run swap in `MemCifSource` / `MemCifSink` via `use_io(...)`.

`direc` is one of the historical category names: 'nodes', 'edges',
'templates' (inputs) and 'output_cifs', 'check_cifs' (outputs). Keeping these
string keys means `cifname` stays a pure identity token everywhere else in the
codebase — we do not have to untangle its dual use as label and path.
"""
from __future__ import annotations

import contextlib
import glob
import os


# --------------------------------------------------------------------------- #
# Sources (inputs: nodes / edges / templates)
# --------------------------------------------------------------------------- #
class CifSource:
    """Abstract provider of CIF text and directory listings by category."""

    def read_text(self, direc, cifname):
        raise NotImplementedError

    def read_lines(self, direc, cifname):
        """Return non-empty lines, matching the historical
        `filter(None, cif.read().split('\\n'))` idiom used by every reader."""
        return [ln for ln in self.read_text(direc, cifname).split("\n") if ln]

    def listdir(self, direc):
        raise NotImplementedError


class DirCifSource(CifSource):
    """Filesystem source (default). Preserves the original behavior exactly.

    `roots` optionally remaps a category to a concrete directory; by default a
    category maps to a same-named subdirectory of `base` (cwd), i.e. the
    classic `./nodes`, `./edges`, `./templates` layout.
    """

    def __init__(self, base=".", roots=None):
        self.base = base
        self.roots = roots or {}

    def _dir(self, direc):
        return self.roots.get(direc, os.path.join(self.base, direc))

    def read_text(self, direc, cifname):
        with open(os.path.join(self._dir(direc), cifname), "r") as fh:
            return fh.read()

    def listdir(self, direc):
        d = self._dir(direc)
        return [f for f in os.listdir(d) if not f.startswith(".")]


class MemCifSource(CifSource):
    """In-memory source: no filesystem access.

    `data` maps category -> {cifname: cif_text}, e.g.
        {'nodes': {'n1.cif': '...'}, 'edges': {...}, 'templates': {...}}
    A `.cif` file path supplied by a caller can be pre-loaded into this dict
    via `add_file(...)`, so "objects or file paths" both funnel to text here.
    """

    def __init__(self, data=None):
        self.data = {k: dict(v) for k, v in (data or {}).items()}

    def add(self, direc, cifname, text):
        self.data.setdefault(direc, {})[cifname] = text
        return self

    def add_file(self, direc, path, cifname=None):
        with open(path, "r") as fh:
            text = fh.read()
        return self.add(direc, cifname or os.path.basename(path), text)

    def read_text(self, direc, cifname):
        try:
            return self.data[direc][cifname]
        except KeyError:
            raise FileNotFoundError(f"{direc}/{cifname} not in MemCifSource")

    def listdir(self, direc):
        return sorted(self.data.get(direc, {}).keys())


# --------------------------------------------------------------------------- #
# Sinks (outputs: output_cifs / check_cifs)
# --------------------------------------------------------------------------- #
class CifSink:
    """Abstract store for produced CIF text."""

    def write(self, direc, cifname, text):
        raise NotImplementedError

    # The catenation-merge step (see tobacco.py) historically globbed, read
    # back, and removed intermediate '*_CAT*' files on disk. These three
    # methods let it do the same over whatever backing store is in use.
    def glob(self, direc, pattern):
        raise NotImplementedError

    def read_text(self, direc, cifname):
        raise NotImplementedError

    def remove(self, direc, cifname):
        raise NotImplementedError


class DirCifSink(CifSink):
    """Filesystem sink (default)."""

    def __init__(self, base=".", roots=None):
        self.base = base
        self.roots = roots or {}

    def _dir(self, direc):
        d = self.roots.get(direc, os.path.join(self.base, direc))
        return d

    def write(self, direc, cifname, text):
        d = self._dir(direc)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, cifname), "w") as fh:
            fh.write(text)

    def glob(self, direc, pattern):
        return [os.path.basename(p)
                for p in glob.glob(os.path.join(self._dir(direc), pattern))]

    def read_text(self, direc, cifname):
        with open(os.path.join(self._dir(direc), cifname), "r") as fh:
            return fh.read()

    def remove(self, direc, cifname):
        try:
            os.remove(os.path.join(self._dir(direc), cifname))
        except FileNotFoundError:
            pass


class MemCifSink(CifSink):
    """In-memory sink: collects produced CIFs as {direc: {cifname: text}}."""

    def __init__(self):
        self.data = {}

    def write(self, direc, cifname, text):
        self.data.setdefault(direc, {})[cifname] = text

    def glob(self, direc, pattern):
        import fnmatch
        return sorted(fnmatch.filter(self.data.get(direc, {}).keys(), pattern))

    def read_text(self, direc, cifname):
        return self.data[direc][cifname]

    def remove(self, direc, cifname):
        self.data.get(direc, {}).pop(cifname, None)

    # Convenience for callers/tests.
    def outputs(self):
        return dict(self.data.get("output_cifs", {}))


# --------------------------------------------------------------------------- #
# Active source/sink (module-global, pluggable)
# --------------------------------------------------------------------------- #
# The *active* backends. These are rebindable; consumers must NOT capture them
# directly (see the proxy note below).
_ACTIVE_SOURCE = DirCifSource()
_ACTIVE_SINK = DirCifSink()


class _Proxy:
    """Attribute-forwarding proxy to whichever backend is currently active.

    Modules do `from cif_io import SOURCE, SINK` at import time, which binds the
    *name* in their namespace. If SOURCE were a plain module global, rebinding it
    (via use_io) would not be visible to those modules. This proxy forwards every
    attribute access to the current backend, so swapping backends at runtime is
    seen everywhere without changing the import style.
    """

    __slots__ = ("_which",)

    def __init__(self, which):
        object.__setattr__(self, "_which", which)

    def _target(self):
        return _ACTIVE_SOURCE if self._which == "source" else _ACTIVE_SINK

    def __getattr__(self, name):
        return getattr(self._target(), name)


SOURCE = _Proxy("source")
SINK = _Proxy("sink")


def set_source(source):
    global _ACTIVE_SOURCE
    _ACTIVE_SOURCE = source


def set_sink(sink):
    global _ACTIVE_SINK
    _ACTIVE_SINK = sink


@contextlib.contextmanager
def use_io(source=None, sink=None):
    """Temporarily install a source and/or sink, restoring the prior ones.

    Enables safe, re-entrant in-memory runs:
        with use_io(MemCifSource(...), MemCifSink()) as (src, snk):
            ...
    Yields (source, sink) actually in effect.
    """
    global _ACTIVE_SOURCE, _ACTIVE_SINK
    prev_src, prev_sink = _ACTIVE_SOURCE, _ACTIVE_SINK
    if source is not None:
        _ACTIVE_SOURCE = source
    if sink is not None:
        _ACTIVE_SINK = sink
    try:
        yield _ACTIVE_SOURCE, _ACTIVE_SINK
    finally:
        _ACTIVE_SOURCE, _ACTIVE_SINK = prev_src, prev_sink
