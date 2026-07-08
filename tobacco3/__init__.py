# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
#
# NEW FILE: package init exposing the public, filesystem-independent API.
# The historical flat modules now live inside this package (tobacco3/), so
# generic names (api, config, scale, ...) no longer pollute the global
# top-level namespace. Users import the stable surface from here:
#
#     from tobacco3 import generate_mof, TobaccoConfig
"""Topologically Based Crystal Constructor (ToBaCCo) — importable package."""

from .api import (
    generate_mof,
    generate_mofs,
    BuildingBlock,
    Template,
    MofJob,
    MofResult,
    MofBatchResult,
)
from .config import TobaccoConfig
from .cif_io import (
    use_io,
    set_source,
    set_sink,
    DirCifSource,
    MemCifSource,
    DirCifSink,
    MemCifSink,
)

__all__ = [
    "generate_mof",
    "generate_mofs",
    "BuildingBlock",
    "Template",
    "MofJob",
    "MofResult",
    "MofBatchResult",
    "TobaccoConfig",
    "use_io",
    "set_source",
    "set_sink",
    "DirCifSource",
    "MemCifSource",
    "DirCifSink",
    "MemCifSink",
]

__version__ = "3.1.0"
