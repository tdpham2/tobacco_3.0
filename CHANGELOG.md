# Changelog — modifications to ToBaCCo 3.0

This is a modified distribution of ToBaCCo 3.0 (original © 2019 Ryther Anderson,
GPLv3). Per GPLv3 §5(a), changes are recorded here with dates. All modifications
remain licensed under GPLv3.

## 3.1.0 — parallel construction

### 2026-07-07 (parallel MOF construction)
- **Added** a programmatic batch API `generate_mofs(jobs, n_jobs=None)` and a
  `MofJob` input dataclass to `tobacco3/api.py` (exported from `tobacco3`).
  Each job is one independent build (a template + nodes + edges + optional
  `TobaccoConfig`); jobs run across a `concurrent.futures.ProcessPoolExecutor`
  (`n_jobs=None`→`os.cpu_count()`, `n_jobs=1`→in-process). Inputs are coerced to
  CIF text in the parent so every job is picklable under `spawn`; each build runs
  hermetically via the existing per-call `MemCifSource`/`MemCifSink`. Returns one
  `MofBatchResult` per job (label, results, error) in input order; a job that
  raises is isolated and reported rather than killing the batch.
- **Fixed** the CLI `RUN_PARALLEL` path so it now works with custom
  `--templates/--nodes/--edges/--out` paths. Workers run a top-level
  `_run_template_worker` that re-installs the I/O seam from plain-dict roots
  (`set_source`/`set_sink`) inside each process, so spawned workers no longer
  depend on inheriting the parent's runtime source/sink. Replaced the
  fire-and-forget `Pool.map_async` with a `ProcessPoolExecutor` that waits on
  futures and reports per-template failures. Removed the `SystemExit` guard that
  previously rejected non-default paths.

## 3.1.0 — package refactor

### 2026-07-07 (importable package layout)
- **Changed** the flat top-level modules into a real package `tobacco3/`. The
  pipeline and API modules (`api`, `config`, `cif_io`, `scale`, `place_bbs`,
  `Bio`, ...) now live under `tobacco3/` with a package `__init__.py` and
  relative (`from .module import ...`) imports. Generic module names no longer
  pollute the global top-level namespace.
- **Migration** (external code only): old flat imports were intentionally
  removed. The one-line rule — public symbols `import X` → `from tobacco3
  import X`; internal modules `from mod import Y` → `from tobacco3.mod import Y`.
  The full old→new map for all 20 modules is in [`MIGRATION.md`](MIGRATION.md).
  Most callers only need `from tobacco3 import generate_mof, TobaccoConfig`.
- **Changed** `pyproject.toml` from an explicit `py-modules` list to
  `[tool.setuptools.packages.find] include = ["tobacco3*"]`; console script is
  now `tobacco3.tobacco:_cli_main`; version bumped to `3.1.0`.
- **Added** `matplotlib` to `dependencies` (imported eagerly via
  `scale_animation`; a fresh install previously failed `import tobacco3`).
- **Added** `--templates/--nodes/--edges/--out` flags to the `tobacco` CLI
  (`_cli_main`); defaults reproduce the classic cwd layout, so no-arg runs are
  unchanged. Paths are wired through the I/O seam via `set_source`/`set_sink`.
  `RUN_PARALLEL` rejects non-default paths (spawned workers cannot see the
  runtime-installed source/sink).
- **Changed** `tests/test_golden.py` to invoke `python -m tobacco3.tobacco`
  with the new path flags instead of copying sources and running
  `python tobacco.py`. Test/demo imports updated to `from tobacco3 import ...`.

### 2026-07-07 (modern-dependency compatibility)
- **Fixed** networkx 3.5+ incompatibility that crashed the whole pipeline
  (`scaled_embedding2coords.py`): `nx.shortest_path(G)` with no source/target now
  returns a generator, not a dict. Wrapped in `dict(...)` (backward-compatible).
  Affected both `python tobacco.py` and the `generate_mof` API.
- **Fixed** scipy 1.18+ `OptimizeWarning` by dropping the deprecated L-BFGS-B
  `options={'disp':False}` in `scale.py` (`disp=False` is the default; equivalent).
- **Changed** `tests/cif_compare.py` tolerances (coord `1e-3`, cell `1e-2`) and made
  bond comparison connectivity-based (atom pair + type, not the coord-derived
  distance). Rationale: the L-BFGS-B scaling step converges to values that vary in
  ~the 5th decimal across scipy/BLAS versions; bitwise goldens were brittle. Verified
  the refactored code is numerically identical to pristine HEAD + the nx fix under a
  fixed config (max coord diff 0.00e+00 across all fixtures), so the drift is purely
  environmental, not a regression.
- **Regenerated** `tests/golden/output_cifs/` under the current toolchain
  (scipy 1.18.0 / networkx 3.6.1); the produced file set is unchanged.

### 2026-07-07
- **Added** `tests/` — golden/characterization test suite (`test_golden.py`,
  `cif_compare.py`) that locks the current pipeline output as a regression net
  before refactoring. Committed input fixtures (`tests/fixtures/`) and golden
  outputs (`tests/golden/output_cifs/`). Plus `test_api.py` (in-memory API +
  filesystem-independence) and `test_config.py` (config drift guard).
- **Added** `NOTICE` and this `CHANGELOG.md` for GPLv3 modification hygiene.
- **Added** `pytest` to `requirements.txt` (test-only dependency).
- **Added** `cif_io.py` — pluggable CIF I/O seam (`CifSource`/`CifSink` with
  filesystem and in-memory implementations, `use_io(...)` context manager).
  Decouples the pipeline from the `./nodes ./edges ./templates ./output_cifs`
  working-directory layout.
- **Added** `config.py` — `TobaccoConfig` dataclass; per-call options replacing
  the module-global snapshot. `configuration.py` remains the CLI default.
- **Added** `api.py` — `generate_mof(template, nodes, edges, config)` importable
  entry point returning `MofResult` objects, plus `BuildingBlock`/`Template`
  inputs (path or object). Runs fully in memory; writes nothing to disk.
- **Added** `tobacco_utils.py` — shared `nn`/`nl`/`PBC3DF` (were duplicated
  verbatim in three modules).
- **Changed** `bbcif_properties.py`, `ciftemplate2graph.py`,
  `scaled_embedding2coords.py`, `write_cifs.py`, `tobacco.py` to read/write
  through the I/O seam. `write_cif` split into pure `render_cif(...)` + sink
  write; `cif_read` split into `cif_read_text(...)` + filesystem wrapper;
  catenation merge reworked to operate over the sink (no mid-run disk glob/
  remove).
- **Fixed** `os.join` -> `os.path.join` typo in `write_cifs.write_check_cif`
  (latent crash on the check-file path).
- **Note** the original `python tobacco.py` CLI workflow is unchanged and still
  reproduces prior output (guarded by `tests/test_golden.py`).
