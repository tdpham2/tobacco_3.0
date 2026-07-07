# Migrating to ToBaCCo 3.1 (the `tobacco3` package)

## What changed

Before 3.1, ToBaCCo was a set of **flat modules** at the repo root — you ran
`python tobacco.py` from inside the source directory, and helper code imported
modules by their bare names (`import api`, `from write_cifs import ...`).

In 3.1 those 20 modules moved into a real, installable package, **`tobacco3/`**.
This makes ToBaCCo `pip install`-able and importable from any directory, and it
removes generic names (`api`, `config`, `scale`, `Bio`, …) from the global
top-level namespace so they no longer collide with other packages.

The trade-off: **old flat imports no longer resolve.** `import api` now raises
`ModuleNotFoundError`. This guide is the one-line-per-import fix.

## The rule (one line)

- **Public symbols** — use the package's public API:
  `import X`  →  `from tobacco3 import X`
- **Everything else (internal modules)** — prefix the old module with `tobacco3.`:
  `from <module> import Y`  →  `from tobacco3.<module> import Y`

## Preferred path: the public API

Most external code only ever touched `api` and `config`. For that, just import
from the package top level:

```python
from tobacco3 import (
    generate_mof,        # was: from api import generate_mof
    BuildingBlock,       # was: from api import BuildingBlock
    Template,            # was: from api import Template
    MofResult,           # was: from api import MofResult
    TobaccoConfig,       # was: from config import TobaccoConfig
    # pluggable I/O helpers (were: from cif_io import ...):
    use_io, set_source, set_sink,
    DirCifSource, MemCifSource, DirCifSink, MemCifSink,
)
```

These are exactly the names in `tobacco3.__all__`.

## Full old → new map (all 20 moved modules)

| Old (pre-3.1)                                   | New (3.1+)                                            |
| ----------------------------------------------- | ----------------------------------------------------- |
| `from api import generate_mof`                  | `from tobacco3 import generate_mof`                   |
| `from api import BuildingBlock, Template, MofResult` | `from tobacco3 import BuildingBlock, Template, MofResult` |
| `from config import TobaccoConfig`              | `from tobacco3 import TobaccoConfig`                  |
| `import configuration`                          | `from tobacco3 import configuration`                 |
| `import tobacco` / `tobacco.run_template(...)`  | `from tobacco3 import tobacco` / `tobacco.run_template(...)` |
| `from cif_io import use_io, SOURCE, SINK`       | `from tobacco3 import use_io` / `from tobacco3.cif_io import SOURCE, SINK` |
| `from write_cifs import render_cif, cif_read_text` | `from tobacco3.write_cifs import render_cif, cif_read_text` |
| `from bbcif_properties import cncalc, bbelems`  | `from tobacco3.bbcif_properties import cncalc, bbelems` |
| `from ciftemplate2graph import ct2g`            | `from tobacco3.ciftemplate2graph import ct2g`        |
| `from cycle_cocyle import cycle_cocyle, Bstar_alpha` | `from tobacco3.cycle_cocyle import cycle_cocyle, Bstar_alpha` |
| `from place_bbs import place_nodes, place_edges` | `from tobacco3.place_bbs import place_nodes, place_edges` |
| `from remove_dummy_atoms import remove_Fr`      | `from tobacco3.remove_dummy_atoms import remove_Fr`  |
| `from remove_net_charge import fix_charges`     | `from tobacco3.remove_net_charge import fix_charges` |
| `from SBU_geometry import SBU_coords`           | `from tobacco3.SBU_geometry import SBU_coords`       |
| `from scale import scale`                       | `from tobacco3.scale import scale`                   |
| `from scale_animation import ...`               | `from tobacco3.scale_animation import ...`           |
| `from scaled_embedding2coords import omega2coords` | `from tobacco3.scaled_embedding2coords import omega2coords` |
| `from vertex_edge_assign import vertex_assign`  | `from tobacco3.vertex_edge_assign import vertex_assign` |
| `from adjust_edges import adjust_edges`         | `from tobacco3.adjust_edges import adjust_edges`     |
| `from Bio import SVDSuperimposer`               | `from tobacco3.Bio import SVDSuperimposer`           |
| `from tobacco_utils import nn, nl, PBC3DF`      | `from tobacco3.tobacco_utils import nn, nl, PBC3DF`  |

> `use_io`, `set_source`, `set_sink`, and the `*CifSource`/`*CifSink` classes are
> re-exported at the top level, so `from tobacco3 import use_io` also works. The
> module-level `SOURCE` / `SINK` proxies live in `tobacco3.cif_io`.

## Command line

The old `python tobacco.py` entry point no longer exists. Instead, after
`pip install -e .`:

```bash
# classic behavior — reads ./templates ./nodes ./edges, writes ./output_cifs
tobacco

# or equivalently, without the console script:
python -m tobacco3.tobacco

# new: point at explicit directories
tobacco --templates TEMPLATES --nodes NODES --edges EDGES --out OUT
```

## Installation

```bash
pip install -e .        # editable/dev install from the repo
# or
pip install .           # regular install
```

Then `from tobacco3 import generate_mof` works from any directory — no need to
`cd` into the source tree.
