# Testing conventions

This is a living document — update it whenever a new kind of check, testing
convention, or hard-won debugging lesson turns up. It's a running log of what
we've learned about testing this repo, not a static reference.

## Running the suite

`tests/` is flat — no per-stage subfolders — but each pipeline stage still
needs its own conda env (see README.md#environment-setup), so run each
stage's tests from that stage's env:

```bash
conda run -n segan python -m pytest
conda run -n segimg python -m pytest
conda run -n segcore python -m pytest
```

A bare `pytest` (no file/directory arguments) works from any of the three
envs: `tests/conftest.py`'s `pytest_ignore_collect` hook skips a test file
during collection if that file's declared third-party dependency isn't
importable in the current env (`cellpose` for the segimg tests, `spatialdata`
for segcore, `scanpy` for segan) — see "Why tests/ can stay flat" below for
why this is necessary at all, not just a nicety.

Use `python -m pytest`, not the bare `pytest` command — on this machine
`conda run -n <env> pytest` has intermittently resolved to a system Python
outside the target env and failed with `ModuleNotFoundError` for that env's
core dependency (`numpy` for segan, `anndata` for segcore, `numpy` for
segimg). `python -m pytest` always uses the interpreter you asked for.

`tests/test_code_hygiene.py` is pure static analysis (AST/regex over source
text, no package imports) and scans all of `src/segbench` at once, so it
runs fine from any one of the three envs and is never skipped by
`conftest.py` — it doesn't need to be re-run per-env, just run once from
whichever env is convenient.

Run a single file the same way, e.g. `conda run -n segimg python -m pytest
tests/test_io.py -v`.

### Lesson: an editable install doesn't move with the repo

After the repo recombination, `segimg`'s and `segcore`'s conda envs still had
editable installs (`pip install -e .`) pointing at each package's *previous*
repo location on disk (a path that predated even the three-repo split moving
into `Transcriptomics-Benchmarking/`, and no longer existed at all). `import
segimg`/`import segcore` failed with a plain `ModuleNotFoundError` — nothing
about the new repo layout was wrong, the installed `.pth` file just pointed
somewhere stale. Also: `conda run -n <env> pip install ...` can resolve to a
system `pip` outside the env (same quirk as the bare `pytest` issue above) —
use `conda run -n <env> python -m pip install --no-deps -e .` to force the
right interpreter. Re-run this once per env after relocating/renaming a repo
that other envs have editable-installed, and again whenever the package tree
under `src/` changes shape (e.g. the `segimg`/`segcore`/`segan` -> single
`segbench` package flatten did this too).

### Lesson: a `tests/` subfolder named after an installed package shadows it

Earlier in this repo's history, `tests/` was briefly split into
`tests/segan/`, `tests/segimg/`, `tests/segcore/` subfolders (each with an
`__init__.py`), before being flattened back to one directory. That subfolder
naming collided with the installed `segan`/`segimg`/`segcore` package names:
pytest's default ("prepend") import mode walks up from a test file through
`__init__.py` ancestors to find the first directory *without* one, then
inserts that directory at `sys.path[0]` and imports everything under it as
one package rooted there — so `tests/segan/test_compare.py` got imported as
`segan.test_compare`, putting `sys.modules["segan"]` on the *empty test
package* before `from segan.compare import ...` ever ran, shadowing the real
installed package and failing with `ModuleNotFoundError: No module named
'segan.compare'` even though `import segan` alone worked fine everywhere
else. Moot now that `tests/` is flat and the installed package is `segbench`
(no subfolder shares that name), but worth remembering if per-stage
subfolders ever come back: don't name one identically to an installed
package.

## Why tests/ can stay flat

The three envs are genuinely different (`segimg` needs PyTorch/Cellpose;
`segcore` needs neither; `segan` needs scanpy/squidpy/PIL but not PyTorch).
Every *behavioral* test file imports its own package and that package's
dependencies at module scope, so without `conftest.py`'s
`pytest_ignore_collect` hook, a bare `pytest` invocation in any single env
would crash *during collection* trying to import another stage's test file
(e.g. `test_cellpose_run.py`'s top-level `import cellpose` fails in the
`segcore`/`segan` envs). The hook maps each test filename to the one
third-party import that would fail, and skips collecting that file entirely
if the import isn't available — preserving the property the original
three-repo split (and, later, the per-stage `tests/` subfolders) protected,
without needing either.

## What each test file covers

### `tests/test_code_hygiene.py` (any env — never skipped by conftest.py)

AST/regex over source text, no execution, no data needed, no conda env
needed beyond whichever one happens to have pytest installed: no `sys.path`
manipulation (imports should go through the installed packages, not path
hacks), no unused imports, no hardcoded magic numbers duplicated outside
`constants.py` (segan only), no invalid `NDArray[np.number]` annotations
(`np.number` isn't a valid NDArray type parameter — use
`np.floating`/`np.integer`), and a `test_no_superseded_scripts` guard that
asserts a fixed list of old, since-merged script filenames don't exist under
`scripts/` for any of the three stages — this is what would catch someone
reintroducing e.g. the four old per-variant Baysor scripts (merged into
`build_baysor_spatialdata.py --variant {plain,prior,conf,nuclear_prior}`)
instead of adding a new `--variant`.

### segan tests (segan env)

- **`test_compare.py`, `test_spatial.py`** — ordinary unit tests against
  `src/segbench/segan/*`, most using `tmp_path` fixtures rather than real
  data.
- **`test_figure_clarity.py`** — parametrized over every PNG committed under
  `results/figures/`, calling `segan.figure_qa.check_saved_figure()` on
  each. See "Plot clarity" below.

### segimg tests (segimg env)

- **`test_io.py`** — ordinary unit tests against `src/segbench/segimg/io.py`,
  using a `tmp_path` fixture that builds a miniature fake Xenium bundle
  (small DAPI/H&E TIFFs, a handful of transcripts/cells/boundaries as
  parquet). Covers ROI cropping in pixel space (`load_roi_dapi`), H&E page
  band-joining (`load_roi_he`), transcript/cell cropping with origin
  shifting, boundary polygon filtering by `cell_id`, and the
  `extract_roi()` orchestration function (with `load_roi_counts` monkeypatched
  out, since it depends on `scanpy.read_10x_h5` and a real
  `cell_feature_matrix.h5`).
- **`test_cellpose_run.py`** — one test against
  `segbench.segimg.segmentation.cellpose_run.run_cellpose`, monkeypatching
  `cellpose.models.CellposeModel` with a fake that records the arguments it
  was called with. Checks the default single-channel/`channels=[0, 0]`
  behavior and that the returned mask is cast to `int32`. Does not run a
  real CellPose model.
- **`test_segmentation_wrappers.py`** — unit tests against the thin
  subprocess-shelling wrappers in `src/segbench/segimg/segmentation/`:
  `mesmer_run` (both the Docker-CLI path and the in-process
  `deepcell.applications.Mesmer` path), `stardist_run`, and `baysor_run`. All
  of these monkeypatch `subprocess.run` (or, for the in-process Mesmer path,
  inject a fake `deepcell.applications` module into `sys.modules`) and assert
  on the captured command-line arguments or call kwargs — none of them
  actually invoke Docker, Julia, or a separate conda environment.

#### Known limitation: the Docker-based Mesmer path is untested at the integration level

`run_mesmer()` in `src/segbench/segimg/segmentation/mesmer_run.py` shells out
to `bash scripts/run_mesmer.sh`, which runs `docker run --rm ...
vanvalenlab/deepcell-applications:latest mesmer ...` (see
`scripts/run_mesmer.sh`). `test_run_mesmer_nuclear_only_invokes_script_with_expected_args`
and `test_run_mesmer_membrane_file_accepted_but_ignored` in
`test_segmentation_wrappers.py` only check that `run_mesmer()` builds the
right argument list before handing off to `subprocess.run` — `subprocess.run`
itself is mocked, so Docker is never actually invoked, no container is
pulled, and no real mask is produced. There is no test that exercises the
real Docker container end-to-end; verifying the Mesmer nuclear path requires
manually running `snakemake --cores 4
data/processed/roi/mesmer_out/mask.tif` (or `bash scripts/run_mesmer.sh`
directly) with Docker installed and the image pulled, and visually
inspecting the resulting mask.

Similarly, `run_stardist()` and `run_baysor()`'s real conda-env/Julia
invocations (`conda run -n stardist ...`, the Julia Baysor binary) are only
argument-checked against a mocked `subprocess.run`, not actually executed by
the test suite.

### segcore tests (segcore env)

- **`test_quantify.py`** — unit tests for `segbench.segcore.quantify`'s two
  aggregation functions, no real data or fixtures needed. `quantify_cells`
  is checked for correct per-cell/per-gene counts from a synthetic label
  mask + transcript table, centroid conversion to physical units via
  `pixel_size`/`origin`, and that a labeled cell with zero assigned
  transcripts still gets an all-zero row rather than being dropped.
  `quantify_baysor` is checked for correct counts/centroids from a
  synthetic per-molecule segmentation table, including that molecules with
  a NaN cell id (Baysor's unassigned/noise calls) are dropped rather than
  aggregated into a phantom cell.
- **`test_build.py`** — round-trips `build_spatialdata_object()` through an
  actual zarr write + `spatialdata.read_zarr()`, using `tmp_path` and
  `monkeypatch.chdir()` so nothing touches the real `data/spatialdata/`.
  One test covers a mask-based method (asserts the `.labels[...]` entry
  round-trips bit-identical to the input mask, alongside `X`/`obs`), the
  other a maskless method (asserts no `.labels` are written, matching how
  Baysor/Voronoi/10x-native have no pixel mask to carry).

`segcore` has no figure-clarity test, unlike `segan` — this stage never
plots anything; it only reads mask TIFFs and transcript parquet files from
the `segimg` stage and writes `SpatialData` zarr stores. All plotting lives
in `segan`.

The `segimg`/`segcore` test suites above are entirely synthetic-data unit
tests plus static source checks — none of it exercises the scripts under
`scripts/` against real Xenium data (masks, `transcripts_baysor.parquet`,
etc.). Verifying an actual `scripts/*.py` run end-to-end (correct cell
counts, sane capture-rate percentages, a `.zarr` that opens and matches
expectations) currently means running it manually via `conda run -n segcore
python scripts/<script>.py ...` against `data/processed/roi/` and eyeballing
the printed summary line against the equivalent run before any change —
there's no automated regression check tying script output to expected
capture rates or cell counts.

## Plot clarity: automated check + mandatory visual inspection

`test_figure_clarity.py` is a coarse, fast safety net. It flags three things
by inspecting the saved PNG's raw pixels: an undersized render, a
suspiciously blank render, and non-background pixels touching the outer edge
of the image (a proxy for a clipped title or label). It does **not** replace
looking at the figure — it cannot detect overlapping legend entries, text
that's on-canvas but illegible, or bad color choices, and (see next section)
it can even miss real clipping.

The actual requirement, unchanged from before this test existed: after
generating or changing any figure, `Read` the PNG back and look at it. Check
for label/title collisions, clipped text, illegible font sizes at the
figure's saved size, and overlapping legend/axis elements. Do this for every
new or regenerated figure, not just the one you think you changed.

### Lesson: matplotlib can clip text without leaving a trace at the canvas edge

While adding the clarity check, it caught a real bug in
`scripts/run_reference_projection.py`: a two-line rotated y-axis label
collided with a two-line bold title. Collapsing the label to one line made
the border-heuristic pass (0% non-background border pixels) while the label
was **still visibly clipped**, missing its last word — matplotlib's `Agg`
renderer can silently truncate a long rotated label under
`fig.tight_layout()` + `bbox_inches="tight"`, and the resulting crop can end
up small enough that the clipped edge lands *inside* the canvas rather than
at its border, invisible to an edge-pixel heuristic. Only caught by actually
reading the PNG. Fix: `fig.savefig(..., bbox_inches="tight", pad_inches=0.3)`
— a bigger pad gives the renderer's extent estimate room to be wrong without
losing content. Confirm with an isolated repro (see below) before trusting a
fix, not by staring at the same collision and guessing again.

### Lesson: `fig.suptitle()` + multi-row `tight_layout()` collides with row-1 titles

Same repo, same script: a `fig.suptitle()` over a 9-row subplot grid
overlapped the top row's own `ax.set_title()`. `tight_layout()` reserves
space for each panel's title but has no idea a `suptitle()` exists, so on a
tall grid the two sit right on top of each other. Fix (see
`_reserve_suptitle_space()` in that script): call `fig.tight_layout()`
first, then `fig.subplots_adjust(top=fig.subplotpars.top - inches /
fig.get_figheight())` — subtract a fixed **inch** height (not a fixed
fraction) from whatever `tight_layout()` already computed, so it scales
correctly regardless of row count. Getting the sign backwards (adding
instead of subtracting from `top`) silently makes it worse, not better —
verify visually, don't just trust that "a number changed."

### Debugging matplotlib layout bugs: use a fast isolated repro, not the real pipeline

When a figure's layout is wrong, don't iterate by re-running the actual
analysis script — reproduce the plot with fake data and no data loading
(`plt.subplots()` + `ax.plot([0,1],[0,1])` + the same rcParams/figsize/title
strings) in a throwaway script. It renders in under a second, so you can
test five candidate fixes in the time one real pipeline run takes. Only run
the real script once you've confirmed the fix in isolation.

## Adding a new figure-producing script

Call `apply_style()` from `segbench.segan.style` before plotting — it's the single
source of truth for fonts/sizes across every figure in this repo. Keep axis
labels short (see lessons above). After running the script, `Read` every PNG
it wrote, even the ones you didn't expect to change.

## Expensive analysis scripts: cache the slow part, modularize the plots

`scripts/run_reference_projection.py` fits a PCA, runs Leiden clustering
~56 times, and fits/transforms a UMAP — several minutes of work — before it
draws a single figure. Originally that entire pipeline reran from scratch
every time, even for a one-line label tweak, which makes iterating on a
figure's layout painfully slow. Two changes fixed this:

- **Cache the expensive, plot-independent part.** `_run_expensive_analysis()`
  returns a dict of everything the figures need (projections, cluster
  labels, UMAP coords, ...); `main()` pickles it to
  `results/cache/<script>_analysis.pkl` and reuses it on subsequent runs
  unless `--recompute` is passed. Don't cache raw input data (cheap to
  reload) — only the results of clustering/dimensionality-reduction steps
  that take real wall-clock time.
- **Make each figure independently regenerable.** Every figure/table lives
  in its own function (`_fig_umap`, `_fig_density`, ...) taking a shared
  `Context` object; `--figure <name>` regenerates just that one output
  instead of all of them. A single-figure fix went from ~4 minutes
  (recompute everything) to ~10 seconds (load cache, redraw one figure).

If you're about to add a new analysis script with a similarly heavy
computation-then-plot structure, use this pattern from the start rather than
discovering the need for it after burning several full reruns on layout
tweaks. `scripts/run_cross_lineage_bleed.py` follows the same pattern.

## Known limitations

### Leiden clustering results are not exactly reproducible across environments

Rebuilding the `segan` conda environment from a clean `environment.yml` and
rerunning `run_comparison.py` reproduces the transcript-to-cell data
bit-for-bit, but not the Leiden-clustering-dependent metrics (ARI,
disagreement %). Some methods' ARI drifted by up to 0.09, and the Benchmark 2
(H&E anchor) top-2 ranking actually flipped — Mesmer WC density and Cellpose
cyto3 DAPI+density swapped places. `scanpy`, `python-igraph`, `leidenalg`,
and `scikit-learn` were never version-pinned in `environment.yml`; Leiden
clustering builds its neighbor graph via approximate nearest-neighbor search,
which is known to be sensitive to the exact versions of these libraries even
with a fixed `random_state`. This is a pre-existing fragility in the
pipeline itself, not something any particular migration introduced — it
would bite anyone rerunning the original code on a fresh machine.

`environment.yml` now pins `scanpy==1.11.5`, `scikit-learn==1.9.0`,
`python-igraph==1.0.0`, and `leidenalg==0.12.0` (commit `a143602`) to
whatever happened to be installed when this was caught, so reruns from here
forward are at least self-consistent. That pin does **not** recover the
exact versions that produced the numbers cited in `FULL_PROJECT.md` — those
were never recorded anywhere, so hunting for them isn't worth attempting.
`environment.lock.yml` (a full `conda env export`, added alongside this
note) locks the complete transitive dependency set for anyone who needs the
current env reproduced exactly, but even that is a snapshot of "what's
installed now," not a recovery of the original numbers.

Treat the committed tables under `results/tables/` (a curated subset is
tracked in git specifically so this can't happen silently — see
`.gitignore`) and the numbers in `FULL_PROJECT.md` as the source of truth.
Don't expect a fresh Leiden-dependent rerun (`run_comparison.py`,
`annotate_clusters.py`, and anything downstream of them) to reproduce those
numbers exactly, and don't overwrite the committed tables with a fresh run's
output without diffing first.

### `all_segcore` fails a `snakemake -n` dry run: pre-existing wildcard bug

`rule build_voronoi_spatialdata` in the `Snakefile` (segcore section) declares `output:
f"{SD}/voronoi_{{suffix}}.zarr"` but reads `{detector}` in a `params:`
lambda with no `wildcard_constraints` tying `detector` to `suffix` — running
`snakemake -n` (or `-n all_segcore`/plain `snakemake -n`) fails with
`WildcardError: ... 'detector'` before even reaching `build_voronoi_cellpose`.
This predates the repo recombination (confirmed against the original
`spatial-segmentation-core` repo's `Snakefile`, same error) — it isn't
something the merge introduced, and it isn't fixed here since fixing rule
logic wasn't in scope for the recombination itself. `all_segimg` and
`all_segan` both pass a dry run cleanly. Whoever picks up `segcore` work
next should either merge `detector`/`suffix` into one wildcard or add
`wildcard_constraints`.
