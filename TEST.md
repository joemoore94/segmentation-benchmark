# Testing conventions

This is a living document — update it whenever a new kind of check, testing
convention, or hard-won debugging lesson turns up. It's a running log of what
we've learned about testing this repo, not a static reference.

## Running the suite

```bash
conda run -n segan python -m pytest
```

Use `python -m pytest`, not the bare `pytest` command — on this machine `conda
run -n segan pytest` has intermittently resolved to a system Python
outside the `segan` env and failed with `ModuleNotFoundError: No module
named 'numpy'`. `python -m pytest` always uses the interpreter you asked for.

Run a single file or test the same way, e.g. `python -m pytest
tests/test_code_hygiene.py -v`.

## What each test file covers

- **`test_code_hygiene.py`** — static checks (AST/regex over source text, no
  execution): no `sys.path` hacks, no unused imports, no hardcoded magic
  numbers duplicated outside `constants.py`, no invalid `NDArray[np.number]`
  annotations, no superseded/duplicate scripts.
- **`test_compare.py`, `test_spatial.py`** — ordinary unit tests against
  `src/segan/*`, most using `tmp_path` fixtures rather than real data.
  (`test_io.py`, `test_quantify.py`, `test_segmentation_wrappers.py`,
  `test_cellpose_run.py` moved to spatial-segmentation-images/
  spatial-segmentation-core along with the code they test, when this repo
  split off the image-processing and quantification layers.)
- **`test_figure_clarity.py`** — parametrized over every PNG committed under
  `results/figures/`, calling `segan.figure_qa.check_saved_figure()` on
  each. See below.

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

Call `apply_style()` from `segan.style` before plotting — it's the single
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
tweaks.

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
