# tobacco_3.0

# Authors
- Ryther Anderson
- Yamil Colón
- Diego Gómez-Gualdrón

# Motivation
Our Topologically Based Crystal Constructor (ToBaCCo) was developed to rapidly produce molecular representations of porous crystals as crystallographic information (.cif) files, which can then be used for molecular simulation or for materials characterization. 

# Installation and Dependencies
ToBaCCo has been tested for Python 2.7 and Python 3.7. We recommend building a Python 2.7/3.7 environment using Anaconda. You will need the following packages:
- numpy
- networkx
- scipy

To set up a Python X.7 environment first install Anaconda. After installing Anaconda, run:
```
conda create --name my_tobacco python=X.7
```
where my_tobacco is the name of the environment (which can be changed to whatever you like) and X is 2 or 3. ToBaCCo will probably work with Python 3.Y, but has only been tested for 3.7 and 3.8.
Next, load your new environment:
```
conda activate my_tobacco
```
(this command changes for Windows, see https://docs.anaconda.com/anaconda/user-guide/tasks/switch-environment/)
Finally, install the above packages, thus:
```
conda install numpy
conda install networkx
conda install scipy
```
The conda instructions above are the original setup notes. As of 3.1 the
recommended path is to `pip install` the package (see **Install as a package**
below), which pulls in the dependencies for you. Please note that only certain
versions of these packages have been tested. Specifically, for Python 2.7 the
tested versions are numpy=1.14.2, networkx=2.2, and scipy=1.1.0. For Python 3.7
the tested versions are numpy=1.19.1 and numpy=1.15.4, networkx=2.2 and
networkx=2.5, and scipy=1.1.0, scipy=1.3.1, and scipy=1.5.2. 


# Install as a package (recommended)
As of 3.1, ToBaCCo is a real, importable package (`tobacco3`). Install it once
and use it from any directory — no need to `cd` into the source tree:
```
pip install -e .          # editable/dev install from the repo
# or
pip install .             # regular install
```
Dependencies (`numpy`, `networkx`, `scipy`, `matplotlib`) are installed
automatically.

> **Upgrading from a pre-3.1 checkout?** The old flat modules moved into the
> `tobacco3/` package, so bare imports like `import api` / `python tobacco.py`
> no longer work. See [`MIGRATION.md`](MIGRATION.md) for the one-line fix (the
> short version: `import X` → `from tobacco3 import X`).

# Usage

## Command line
After installing, run ToBaCCo via the `tobacco` console command (or
`python -m tobacco3.tobacco`):
```
tobacco
```
With no arguments it reads `templates/`, `nodes/`, `edges/` from the current
directory and writes to `output_cifs/` (the classic behavior). You can also
point at explicit directories:
```
tobacco --templates TEMPLATES --nodes NODES --edges EDGES --out OUT
```
For more details on ToBaCCo inputs, outputs, and configuration see the
ToBaCCo_manual.pdf included with the repository.

## Programmatic API (in-memory, no working-directory layout required)
This modified distribution adds an importable, filesystem-independent API. It
returns the generated structures as objects instead of writing files, so it can
be driven programmatically (e.g. by an agent) from any directory:

```python
from tobacco3 import generate_mof, BuildingBlock, Template, TobaccoConfig

results = generate_mof(
    template=Template.from_cif("templates/dmc.cif"),      # path or Template object
    nodes=[BuildingBlock.from_cif("nodes/4c_1Zn_Ch.cif"),
           BuildingBlock.from_cif("nodes/triazole.cif")],
    edges=[BuildingBlock.from_cif("edges/ntn_edge.cif")],
    config=TobaccoConfig(),                                # per-call options
)

for r in results:
    print(r.cifname, "bond_check_passed:", r.bond_check_passed, "atoms:", r.n_atoms)
    print(r.cif_text)          # CIF contents in memory
    # r.write("out_dir")       # optional: persist to disk
```

`generate_mof` runs entirely in memory (no files created). Building blocks and
templates may be passed as `.cif` file paths or as `BuildingBlock`/`Template`
objects. See `CHANGELOG.md` for the full list of modifications.

## Parallel construction

Independent builds are embarrassingly parallel. `generate_mofs` runs a batch of
`MofJob`s across a process pool (`n_jobs=None` uses all CPUs, `n_jobs=1` runs
in-process for easy debugging):

```python
from tobacco3 import generate_mofs, MofJob, Template, BuildingBlock, TobaccoConfig

jobs = [
    MofJob(template=Template.from_cif("templates/dmc.cif"),
           nodes=[BuildingBlock.from_cif("nodes/4c_1Zn_Ch.cif"),
                  BuildingBlock.from_cif("nodes/triazole.cif")],
           edges=[BuildingBlock.from_cif("edges/ntn_edge.cif")],
           config=TobaccoConfig(),
           label="dmc-run"),
    # ... more jobs
]

for batch in generate_mofs(jobs, n_jobs=4):          # one MofBatchResult per job
    if batch.ok:
        for r in batch.results:
            print(batch.label, r.cifname, r.bond_check_passed)
    else:
        print(batch.label, "FAILED:", batch.error)   # failures are isolated
```

Results come back in job order; a job that raises is captured in its
`MofBatchResult.error` instead of aborting the batch.

The classic CLI can also parallelize over templates by setting `RUN_PARALLEL`
in `configuration.py`; it now honors custom `--templates/--nodes/--edges/--out`
paths.

# License
GNU General Public License v3 (see the LICENSE file). This is a **modified**
distribution of ToBaCCo 3.0; modifications are recorded in `CHANGELOG.md` and
summarized in `NOTICE` (GPLv3 §5). Original work © 2019 Ryther Anderson.
