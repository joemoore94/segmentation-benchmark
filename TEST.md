# Testing conventions

This is a living document - update it whenever a new kind of check, testing
convention, or hard-won debugging lesson turns up. It's a running log of what
we've learned about testing this repo, not a static reference.

## Running the suite

`tests/` is flat - no per-stage subfolders - and, since the `segimg`/
`segcore`/`segan` conda envs were merged into one (`segan`, see
README.md#environment-setup), there's now exactly one env to run the whole
suite from:

```bash
conda run -n segan python -m pytest
```

Use `python -m pytest`, not the bare `pytest` command - on this machine
`conda run -n <env> pytest` has intermittently resolved to a system Python
outside the target env and failed with `ModuleNotFoundError` for that env's
core dependency (`numpy`). `python -m pytest` always uses the interpreter
you asked for.

Run a single file the same way, e.g. `conda run -n segan python -m pytest
tests/test_io.py -v`.

StarDist and Mesmer still run in their own envs (`stardist`/`mesmer` - see
"Known limitation" notes further down for why), but neither has its own
*test* file that needs a separate env to collect: `test_segmentation_wrappers.py`
covers the `stardist_run`/`mesmer_run`/`baysor_run` wrappers by monkeypatching
`subprocess.run` (or, for Mesmer's in-process path, injecting a fake
`deepcell.applications` module), so it never actually imports `stardist` or
`deepcell` and runs fine from `segan`.

### Lesson: an editable install doesn't move with the repo

Before the `segimg`/`segcore`/`segan` env merge, the `segimg`/`segcore` conda
envs still had editable installs (`pip install -e .`) pointing at each
package's *previous* repo location on disk (a path that predated even the
three-repo split moving into `Transcriptomics-Benchmarking/`, and no longer
existed at all) after the repo recombination. `import segimg`/`import
segcore` failed with a plain `ModuleNotFoundError` - nothing about the new
repo layout was wrong, the installed `.pth` file just pointed somewhere
stale. Also: `conda run -n <env> pip install ...` can resolve to a system
`pip` outside the env (same quirk as the bare `pytest` issue above) - use
`conda run -n <env> python -m pip install --no-deps -e .` to force the right
interpreter. Historical now that there's one env instead of three, but worth
remembering if this repo (or another with a similar multi-env split) ever
relocates again: re-run the editable install once per env after
relocating/renaming a repo other envs have editable-installed, and again
whenever the package tree under `src/` changes shape (e.g. the `segimg`/
`segcore`/`segan` -> single `segbench` package flatten did this too).

### Lesson: a `tests/` subfolder named after an installed package shadows it

Earlier in this repo's history, `tests/` was briefly split into
`tests/segan/`, `tests/segimg/`, `tests/segcore/` subfolders (each with an
`__init__.py`), before being flattened back to one directory. That subfolder
naming collided with the installed `segan`/`segimg`/`segcore` package names:
pytest's default ("prepend") import mode walks up from a test file through
`__init__.py` ancestors to find the first directory *without* one, then
inserts that directory at `sys.path[0]` and imports everything under it as
one package rooted there - so `tests/segan/test_compare.py` got imported as
`segan.test_compare`, putting `sys.modules["segan"]` on the *empty test
package* before `from segan.compare import ...` ever ran, shadowing the real
installed package and failing with `ModuleNotFoundError: No module named
'segan.compare'` even though `import segan` alone worked fine everywhere
else. Moot now that `tests/` is flat and the installed package is `segbench`
(no subfolder shares that name), but worth remembering if per-stage
subfolders ever come back: don't name one identically to an installed
package.

## History: why tests/ used to need a per-env skip hook

Until the `segimg`/`segcore`/`segan` conda envs were merged into one, the
three envs were genuinely different (`segimg` needed PyTorch/Cellpose;
`segcore` needed neither; `segan` needed scanpy/squidpy/PIL but not
PyTorch). Every *behavioral* test file imports its own package and that
package's dependencies at module scope, so a bare `pytest` invocation in any
single env would have crashed *during collection* trying to import another
stage's test file (e.g. `test_cellpose_run.py`'s top-level `import cellpose`
failing in the `segcore`/`segan` envs). `tests/conftest.py` used to carry a
`pytest_ignore_collect` hook that mapped each test filename to the one
third-party import that would fail, and skipped collecting that file
entirely if the import wasn't available. Now that all three stages'
dependencies are importable from the one shared env, nothing is ever
skipped - `conftest.py` had nothing left to do and was deleted, and a bare
`pytest` collects and runs every file in `tests/` in one invocation.

## What each test file covers

### `tests/test_code_hygiene.py` (any env - never skipped by conftest.py)

AST/regex over source text, no execution, no data needed, no conda env
needed beyond whichever one happens to have pytest installed: no `sys.path`
manipulation (imports should go through the installed packages, not path
hacks), no unused imports, no hardcoded magic numbers duplicated outside
`constants.py` (segan only), no invalid `NDArray[np.number]` annotations
(`np.number` isn't a valid NDArray type parameter - use
`np.floating`/`np.integer`), and a `test_no_superseded_scripts` guard that
asserts a fixed list of old, since-merged script filenames don't exist under
`scripts/` for any of the three stages - this is what would catch someone
reintroducing e.g. the four old per-variant Baysor scripts (merged into
`build_baysor_spatialdata.py --variant {plain,prior,conf,nuclear_prior}`)
instead of adding a new `--variant`.

### segan tests (`src/segbench/segan/*`)

- **`test_compare.py`, `test_spatial.py`** - ordinary unit tests against
  `src/segbench/segan/*`, most using `tmp_path` fixtures rather than real
  data.
- **`test_figure_clarity.py`** - parametrized over every PNG committed under
  `results/figures/`, calling `segan.figure_qa.check_saved_figure()` on
  each. See "Plot clarity" below.

### segimg tests (`src/segbench/segimg/*`)

- **`test_io.py`** - ordinary unit tests against `src/segbench/segimg/io.py`,
  using a `tmp_path` fixture that builds a miniature fake Xenium bundle
  (small DAPI/H&E TIFFs, a handful of transcripts/cells/boundaries as
  parquet). Covers ROI cropping in pixel space (`load_roi_dapi`), H&E page
  band-joining (`load_roi_he`), transcript/cell cropping with origin
  shifting, boundary polygon filtering by `cell_id`, and the
  `extract_roi()` orchestration function (with `load_roi_counts` monkeypatched
  out, since it depends on `scanpy.read_10x_h5` and a real
  `cell_feature_matrix.h5`).
- **`test_cellpose_run.py`** - one test against
  `segbench.segimg.segmentation.cellpose_run.run_cellpose`, monkeypatching
  `cellpose.models.CellposeModel` with a fake that records the arguments it
  was called with. Checks the default single-channel/`channels=[0, 0]`
  behavior and that the returned mask is cast to `int32`. Does not run a
  real CellPose model.
- **`test_segmentation_wrappers.py`** - unit tests against the thin
  subprocess-shelling wrappers in `src/segbench/segimg/segmentation/`:
  `mesmer_run` (both the Docker-CLI path and the in-process
  `deepcell.applications.Mesmer` path), `stardist_run`, and `baysor_run`. All
  of these monkeypatch `subprocess.run` (or, for the in-process Mesmer path,
  inject a fake `deepcell.applications` module into `sys.modules`) and assert
  on the captured command-line arguments or call kwargs - none of them
  actually invoke Docker, Julia, or a separate conda environment.

#### Known limitation: the Docker-based Mesmer path is untested at the integration level

`run_mesmer()` in `src/segbench/segimg/segmentation/mesmer_run.py` shells out
to `bash scripts/run_mesmer.sh`, which runs `docker run --rm ...
vanvalenlab/deepcell-applications:latest mesmer ...` (see
`scripts/run_mesmer.sh`). `test_run_mesmer_nuclear_only_invokes_script_with_expected_args`
and `test_run_mesmer_membrane_file_accepted_but_ignored` in
`test_segmentation_wrappers.py` only check that `run_mesmer()` builds the
right argument list before handing off to `subprocess.run` - `subprocess.run`
itself is mocked, so Docker is never actually invoked, no container is
pulled, and no real mask is produced. There is no test that exercises the
real Docker container end-to-end; verifying the Mesmer nuclear path requires
manually running `snakemake --cores 4
data/processed/roi/mesmer_out/mask.tif` (or `bash scripts/run_mesmer.sh`
directly) with Docker installed and the image pulled, and visually
inspecting the resulting mask.

Similarly, `run_stardist()` and `run_baysor()`'s real conda-env/Julia
invocations (`conda run -n mesmer ...`, the Julia Baysor binary) are only
argument-checked against a mocked `subprocess.run`, not actually executed by
the test suite - except for the one-off manual verification described in
"StarDist and Mesmer now share one env" below.

### segcore tests (`src/segbench/segcore/*`)

- **`test_quantify.py`** - unit tests for `segbench.segcore.quantify`'s two
  aggregation functions, no real data or fixtures needed. `quantify_cells`
  is checked for correct per-cell/per-gene counts from a synthetic label
  mask + transcript table, centroid conversion to physical units via
  `pixel_size`/`origin`, and that a labeled cell with zero assigned
  transcripts still gets an all-zero row rather than being dropped.
  `quantify_baysor` is checked for correct counts/centroids from a
  synthetic per-molecule segmentation table, including that molecules with
  a NaN cell id (Baysor's unassigned/noise calls) are dropped rather than
  aggregated into a phantom cell.
- **`test_build.py`** - round-trips `build_spatialdata_object()` through an
  actual zarr write + `spatialdata.read_zarr()`, using `tmp_path` and
  `monkeypatch.chdir()` so nothing touches the real `data/spatialdata/`.
  One test covers a mask-based method (asserts the `.labels[...]` entry
  round-trips bit-identical to the input mask, alongside `X`/`obs`), the
  other a maskless method (asserts no `.labels` are written, matching how
  Baysor/Voronoi/10x-native have no pixel mask to carry).

`segcore` has no figure-clarity test, unlike `segan` - this stage never
plots anything; it only reads mask TIFFs and transcript parquet files from
the `segimg` stage and writes `SpatialData` zarr stores. All plotting lives
in `segan`.

The `segimg`/`segcore` test suites above are entirely synthetic-data unit
tests plus static source checks - none of it exercises the scripts under
`scripts/` against real Xenium data (masks, `transcripts_baysor.parquet`,
etc.). Verifying an actual `scripts/*.py` run end-to-end (correct cell
counts, sane capture-rate percentages, a `.zarr` that opens and matches
expectations) currently means running it manually via `conda run -n segan
python scripts/<script>.py ...` against `data/processed/roi/` and eyeballing
the printed summary line against the equivalent run before any change -there's no automated regression check tying script output to expected
capture rates or cell counts.

## Plot clarity: automated check + mandatory visual inspection

`test_figure_clarity.py` is a coarse, fast safety net. It flags three things
by inspecting the saved PNG's raw pixels: an undersized render, a
suspiciously blank render, and non-background pixels touching the outer edge
of the image (a proxy for a clipped title or label). It does **not** replace
looking at the figure - it cannot detect overlapping legend entries, text
that's on-canvas but illegible, or bad color choices, and (see next section)
it can even miss real clipping.

The actual requirement, unchanged from before this test existed: after
generating or changing any figure, `Read` the PNG back and look at it. Check
for label/title collisions, clipped text, illegible font sizes at the
figure's saved size, and overlapping legend/axis elements. Do this for every
new or regenerated figure, not just the one you think you changed.

### Lesson: an image-preview tool that downscales to fit its own display width will hide illegible text - resize to the real embed width first

Spent several iterations "enlarging" `negative_marker.png` for legibility by
increasing `figsize` and font sizes together, re-`Read`ing the PNG each time
and seeing a crisp, readable figure - yet the actual complaint (axis/tick
labels too small to read) never went away. Root cause: growing canvas size
and font size *in lockstep* leaves the font-size-to-canvas-width ratio
unchanged, so the image looks identical at any zoom level; only the absolute
pixel count grew (6379x5759 in one case). And whatever tool renders the PNG
back for inspection downscales it to fit its own fixed display width (about
2000px in this environment) regardless of the source resolution, so a huge,
proportionally-unchanged image still renders "big and clear" in that preview
even though a 900px-wide embed (a typical rendered-README content column) of
the same file has near-illegible 8px text.

Fix / standing practice: before declaring a dense multi-panel figure legible,
resize a copy down to a realistic embed width and inspect *that* copy, not
the native file:

```python
from PIL import Image
im = Image.open("results/figures/whatever.png")
target_w = 900  # ~ a rendered README's content column width
im.resize((target_w, round(im.size[1] * target_w / im.size[0]))).save("/tmp/preview.png")
```

Then `Read` `/tmp/preview.png`. If a figure crams a many-category axis (a
29-method axis, in this case) onto X, no amount of uniform figsize/font
scaling fixes it - X is bounded by whatever width the image renders at, so
more methods only ever means smaller text. Y has no such ceiling (a reader
scrolls, doesn't get squeezed), so the actual fix is putting the dense axis
on Y: `negative_marker_pairs.png` (the per-pair violation-rate heatmap) went
from 11 rows x 29 rotated-and-illegible columns to 29 legible rows x 11
short columns; `negative_marker.png`'s bar chart already had the 29-method
axis on Y and needed no such change, just more height.

### Lesson: matplotlib can clip text without leaving a trace at the canvas edge

While adding the clarity check, it caught a real bug in
`scripts/run_reference_projection.py`: a two-line rotated y-axis label
collided with a two-line bold title. Collapsing the label to one line made
the border-heuristic pass (0% non-background border pixels) while the label
was **still visibly clipped**, missing its last word - matplotlib's `Agg`
renderer can silently truncate a long rotated label under
`fig.tight_layout()` + `bbox_inches="tight"`, and the resulting crop can end
up small enough that the clipped edge lands *inside* the canvas rather than
at its border, invisible to an edge-pixel heuristic. Only caught by actually
reading the PNG. Fix: `fig.savefig(..., bbox_inches="tight", pad_inches=0.3)` -
a bigger pad gives the renderer's extent estimate room to be wrong without
losing content. Confirm with an isolated repro (see below) before trusting a
fix, not by staring at the same collision and guessing again.

### Lesson: `fig.suptitle()` + multi-row `tight_layout()` collides with row-1 titles

Same repo, same script: a `fig.suptitle()` over a 9-row subplot grid
overlapped the top row's own `ax.set_title()`. `tight_layout()` reserves
space for each panel's title but has no idea a `suptitle()` exists, so on a
tall grid the two sit right on top of each other. Fix (see
`_reserve_suptitle_space()` in that script): call `fig.tight_layout()`
first, then `fig.subplots_adjust(top=fig.subplotpars.top - inches /
fig.get_figheight())` - subtract a fixed **inch** height (not a fixed
fraction) from whatever `tight_layout()` already computed, so it scales
correctly regardless of row count. Getting the sign backwards (adding
instead of subtracting from `top`) silently makes it worse, not better -verify visually, don't just trust that "a number changed."

### Lesson: adjacent tick/annotation labels collide if they're wider than the spacing between them, regardless of where you put them

While building `scripts/make_synthesis_figures.py`'s rank-bump chart
(3 columns at x = 0, 1, 2) and factorial heatmap (4 columns), long labels
collided with their neighbors three separate times, and moving the text
didn't fix it - only shortening it did. First attempt: two-line
`ax.set_xticklabels(["B1\nvs. 10x native", ...])` - the second lines of
adjacent ticks overlapped in the middle of the chart. Second attempt: moved
the same text to `ax.text()` annotations above the plot instead of tick
labels - collided again, in the same place, because the problem was never
*where* the text was anchored, it was that the text's rendered width
exceeded the ~1-data-unit gap between columns. Fix: drop the long text from
the chart entirely (short "B1"/"B2"/"B3" ticks only) and put the full
meaning in the figure caption instead. Separately, the factorial heatmap's
x-tick labels ("Geometric 10µm", "Geometric 20µm", ...) collided
horizontally until given `rotation=20, ha="right"`. Lesson: if two adjacent
labels collide, check label *width* against available spacing before trying
a different placement - repositioning text that's simply too wide for its
slot reproduces the same collision at the new location.

### Lesson: `adjust_text`'s force-directed solver doesn't reliably resolve dense label clusters - use a deterministic column instead

Tried on two different dense-label problems in this repo, and made things
worse both times rather than better:

- The rank-bump chart's B1/B3 side labels (single column, ~9 labels): with
  no notion of "keep relative order," it swapped and fully overlapped
  labels that were only one rank apart.
- `negative_marker.png`'s violation-vs-transcripts scatter (13 callout
  labels over a real 2D point cloud): passing every point as an explicit
  avoid-set (`x=`/`y=` args) and cranking `force_static` stopped labels
  landing on unlabeled points, but pushed two labels into each other
  instead (`force_static` repels labels from points; the collision was
  label-vs-label, which needed `force_text`). Increasing `force_text` and
  `max_move` fixed that specific pair but is whack-a-mole in general - each
  round of tuning fixed the case just inspected and regressed another one
  a few points away, because the cluster is dense enough that *something*
  always ends up fighting for the same few pixels.

Fix, both times: don't place labels at the point at all. Put every callout
label in a single margin column, spread with `spread_labels()`
(`src/segbench/segan/style.py` - greedy sort + fixed minimum gap, provably
collision-free for one column regardless of how tightly the underlying
points cluster), and connect label to point with a plain leader line.
`spread_labels()` is shared between `make_synthesis_figures.py`'s bump
chart (labels beside the plot, x fixed in data coords) and
`run_negative_marker.py`'s scatter (labels in a right-margin column, x
fixed in axes-fraction coords via `ax.annotate(..., textcoords=("axes
fraction", "data"))`) - same function, two different coordinate systems for
where the column itself sits.

### Lesson: `adjust_text`'s default stop condition (`time_lim`) makes output non-deterministic across reruns

The one remaining `adjust_text` call in this repo (`fig_b2_b3_scatter()` -sparse enough that the solver works fine here, see above) produced a
different PNG (different md5, and on inspection, labels nudged by a few
pixels) on three consecutive runs of the exact same code against the exact
same data. Cause: when neither `time_lim` nor `iter_lim` is passed,
`adjust_text` defaults `time_lim = 1` (second) - a wall-clock budget, so the
number of solver iterations that complete before it cuts off depends on
system load at the time, not just the input. (The library's internal random
tie-breaking for perfectly-overlapping labels is already seeded - `rng =
np.random.default_rng(42)` - so that part was never the source; it was
purely the timer.) Fix: pass `iter_lim=500` and leave `time_lim` unset --
`adjust_text` only falls back to the 1-second default when *both* are
`None`, so setting just `iter_lim` removes the wall-clock cutoff entirely
and makes the result reproducible. Verified with three consecutive reruns
producing an identical md5.

### Debugging matplotlib layout bugs: use a fast isolated repro, not the real pipeline

When a figure's layout is wrong, don't iterate by re-running the actual
analysis script - reproduce the plot with fake data and no data loading
(`plt.subplots()` + `ax.plot([0,1],[0,1])` + the same rcParams/figsize/title
strings) in a throwaway script. It renders in under a second, so you can
test five candidate fixes in the time one real pipeline run takes. Only run
the real script once you've confirmed the fix in isolation.

## Adding a new figure-producing script

Call `apply_style()` from `segbench.segan.style` before plotting - it's the single
source of truth for fonts/sizes across every figure in this repo. Keep axis
labels short (see lessons above). After running the script, `Read` every PNG
it wrote, even the ones you didn't expect to change.

## Expensive analysis scripts: cache the slow part, modularize the plots

`scripts/run_reference_projection.py` fits a PCA, runs Leiden clustering
~56 times, and fits/transforms a UMAP - several minutes of work - before it
draws a single figure. Originally that entire pipeline reran from scratch
every time, even for a one-line label tweak, which makes iterating on a
figure's layout painfully slow. Two changes fixed this:

- **Cache the expensive, plot-independent part.** `_run_expensive_analysis()`
  returns a dict of everything the figures need (projections, cluster
  labels, UMAP coords, ...); `main()` pickles it to
  `results/cache/<script>_analysis.pkl` and reuses it on subsequent runs
  unless `--recompute` is passed. Don't cache raw input data (cheap to
  reload) - only the results of clustering/dimensionality-reduction steps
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
(H&E anchor) top-2 ranking actually flipped - Mesmer WC density and Cellpose
cyto3 DAPI+density swapped places. `scanpy`, `python-igraph`, `leidenalg`,
and `scikit-learn` were never version-pinned in `environment.yml`; Leiden
clustering builds its neighbor graph via approximate nearest-neighbor search,
which is known to be sensitive to the exact versions of these libraries even
with a fixed `random_state`. This is a pre-existing fragility in the
pipeline itself, not something any particular migration introduced - it
would bite anyone rerunning the original code on a fresh machine.

`environment.yml` now pins `scanpy==1.11.5`, `scikit-learn==1.9.0`,
`python-igraph==1.0.0`, and `leidenalg==0.12.0` (commit `a143602`) to
whatever happened to be installed when this was caught, so reruns from here
forward are at least self-consistent. That pin does **not** recover the
exact versions that produced the numbers cited in `FULL_PROJECT.md` - those
were never recorded anywhere, so hunting for them isn't worth attempting.
`environment.lock.yml` (a full `conda env export`, added alongside this
note) locks the complete transitive dependency set for anyone who needs the
current env reproduced exactly, but even that is a snapshot of "what's
installed now," not a recovery of the original numbers.

Treat the committed tables under `results/tables/` (a curated subset is
tracked in git specifically so this can't happen silently - see
`.gitignore`) and the numbers in `FULL_PROJECT.md` as the source of truth.
Don't expect a fresh Leiden-dependent rerun (`run_comparison.py`,
`annotate_clusters.py`, and anything downstream of them) to reproduce those
numbers exactly, and don't overwrite the committed tables with a fresh run's
output without diffing first.

### Fixed: `all_segcore` used to fail a `snakemake -n` dry run

`rule build_voronoi_spatialdata` in the `Snakefile` (segcore section) used to
declare `output: f"{SD}/voronoi_{{suffix}}.zarr"` but read `{detector}` in
`input:`/a `params:` lambda with no `wildcard_constraints` tying `detector`
to `suffix` - running `snakemake -n` (or `-n all_segcore`/plain `snakemake
-n`) failed with `WildcardError: ... 'detector'` before even reaching
`build_voronoi_cellpose`. This predated the repo recombination (confirmed
against the original `spatial-segmentation-core` repo's `Snakefile`, same
error). Fixed by referencing `{{suffix}}` directly in `input:` and using
`{wildcards.suffix}` in `shell:` (dropping the now-redundant `params:`
block), matching the style already used elsewhere in the file (e.g. the
`run_watershed` rule). `detector` and `suffix` were always the same value for
this rule; there was never a real second wildcard. `snakemake -n` and
`snakemake -n all_segcore` both pass a full dry run cleanly now.

### Env consolidation: 5 conda envs down to 2 (`segan`, `mesmer`)

Originally `segimg`, `segcore`, `segan`, `stardist`, and `mesmer` were five
separate conda envs. Checked each merge candidate against real package
metadata rather than assuming:

**`segimg` + `segcore` + `segan` → `segan`.** All three were Python 3.11
with no conflicting pins (`environment-segimg.yml`/`environment-segcore.yml`
folded into `environment.yml`, then deleted). Clean merge - no version
conflicts - except for one regression caught during verification: `conda env
update -n segan -f environment.yml` silently pulled in **pandas 3.0.3**
(neither old `environment.yml` nor `environment-segimg.yml`/
`environment-segcore.yml` pinned pandas), where the untouched `segimg`/
`segcore` envs were both on 2.3.3. Pandas 3.0's new default nullable-string
dtype for the `obs` index broke `test_build.py`'s zarr round-trip tests with
`RuntimeError: anndata.settings.allow_write_nullable_strings is False,
because writing of pd.arrays.{StringArray,ArrowStringArray} is new and not
supported in anndata < 0.11` - a real behavior change from an unrelated
dependency re-resolution, not something obviously connected to adding
PyTorch/Cellpose/scikit-image. Fixed by pinning `pandas<3` in
`environment.yml`. This is exactly the class of silent-drift risk the Leiden
non-determinism note above warns about - re-verify the full test suite after
any env merge or update, don't just check that the packages you meant to add
installed.

Once merged, `tests/conftest.py`'s `pytest_ignore_collect` hook (see git
history) had nothing left to gate - every stage's dependencies are
importable from the one env - so it was deleted rather than kept as dead
code. A bare `pytest` from `segan` now collects and passes all tests in one
invocation with zero skips.

**`stardist` + `mesmer` → `mesmer`.** `deepcell==0.12.10` declares
`Requires-Dist: tensorflow~=2.8.0` (`pip show`'s `Requires:` field doesn't
show version specifiers - check the `.dist-info/METADATA` file's
`Requires-Dist` lines directly). `stardist==0.9.2`/`csbdeep==0.8.2` declare
**no** TensorFlow requirement in their base install at all (only via an
unused `tf1` extra) - the `tensorflow-cpu==2.21.0` in the old standalone
`stardist` env was just whatever was latest when that env was built, not
something StarDist itself demanded. Both envs already independently used
Python 3.10.20.

Validated before adopting, not just assumed: cloned `mesmer` to a throwaway
env (`conda create -n <tmp> --clone mesmer`), `pip install stardist==0.9.2
csbdeep==0.8.2` into the clone - installed cleanly, zero conflicts, every
dependency `stardist`/`csbdeep` needed was already satisfied by `mesmer`'s
exact existing pins (numpy, scipy, matplotlib, scikit-image, tifffile,
imageio all matched exactly; only `numba`/`llvmlite`/`csbdeep`/`stardist`
themselves were new). Then ran the real `scripts/run_stardist.py` against
the actual ROI DAPI image through the clone and diffed the output mask
against the committed `data/processed/roi/masks_stardist.tif`:

```text
n_labels: 24745 vs 24745 (exact match, also matches results/tables/cell_counts.csv)
foreground/background pixel agreement: 1.0
foreground IoU: 1.0
per-cell areas, sorted: identical arrays
```

Not literally bit-identical only because StarDist assigns label ID numbers
in whatever order its internal processing produces them, which can differ
run-to-run even with identical results - label IDs are arbitrary, not
meaningful, so this doesn't count against the match. TensorFlow 2.8.4
(Mesmer's pin) vs. 2.21.0 (StarDist's old env) produced functionally
identical segmentation output; StarDist's forward-pass-only inference on a
frozen pretrained model apparently isn't sensitive to the numerical
differences between those two versions, at least not on CPU. Given that
result, installed `stardist`/`csbdeep` into the real `mesmer` env (not just
the clone), confirmed `deepcell` still imports and `tensorflow.__version__`
is still `2.8.4` (untouched), and re-pointed `stardist_run.py`'s
`_CONDA_ENV` at `"mesmer"`. The old standalone `stardist` conda env is no
longer referenced anywhere in this repo but wasn't deleted from disk as
part of this change - remove it manually if you want the disk space back.

Folding the `segan` env (PyTorch, Python 3.11) into this same Python
3.10/TensorFlow 2.8.4 env was not attempted - `segimg`/`segcore`/`segan`
were already merged and fully verified on Python 3.11 by this point, and
redoing that merge on Python 3.10 to chase a single env would have meant
re-verifying all of it again for uncertain benefit. Two envs instead of one
is still a real reduction from the original five, not a shortfall.
