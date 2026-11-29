# Current full122 PMF diagnostic bundle — 29 November 2026

Exact pool: ../selection.json, ../sources.json, ../weights.npz, ../point.json.
122 independent histories;135200 retained frames. No cohort omitted. Initial5ps
production discarded once per history. All publications are in the campaign's
existing plots directory and match relay_progress_ordered_*20261129*.

## Figure and table index

| Dated stem after relay_progress_ordered_ | Content |
| --- | --- |
| overlap_20261129 | Legible full directed122×122 MBAR overlap; measured-median window order |
| overlap_20261129_full_labels | All canonical identities printed on both matrix axes |
| windows_20261129.csv | One-to-one ordering map with source index, median s, count and cutoff |
| neighbors_20261129 | Actual newly adjacent ranked-pair directed overlap; both raw3CV grids; historical overflow |
| neighbors_historical_fixed_grid_20261129.csv |121 actual ranked pairs on unchanged historical grid |
| neighbors_current_full_coverage_20261129.csv |121 actual ranked pairs on same-cell-width/origin bounds extension |
| window_histograms_20261129 | All122 projected-s histograms; sorted rank colors and legend, frozen s-bin edges |
| pmf_support_20261129 | Exact original PMF, raw frames, weight ESS, contributing histories, largest frame fraction |
| bin_support_20261129.csv | Exact per-bin support values |
| reaction_distances_20261129 | Five reactive distances: weighted empirical10–90% and median; raw medians versus actual-s bins |
| CV_distributions_20261129 | Three native CV empirical distributions on the same frozen actual-s bins |
| reaction_distances_actual_frames_20261129 | All135200 native-frame distances versus actual per-frame projected s |
| CV_actual_frames_20261129 | All135200 native-frame CV values versus actual per-frame projected s |
| distance_CV_statistics_20261129.csv | Binwise weighted/raw empirical populations, not confidence intervals |
| window_summary_20261129.csv | Chronological window-level distance/CV summaries and first/last5ps drift, lag1 correlation |
| temporal_halves_20261129 | Exactly two matched within-history chronological half PMF refits, with original full point |
| projection_sensitivity_20261129 | Already qualified hard/BGP/physical q_act/initial-branch2D diagnostics, using original fixed definitions and weights |
| bundle_20261129.json | Numerical/process acceptance and protected fullpoint hashes |

PNG/PDF provided for each figure. Large arrays/full evidence stay here. JSON/JSONL
are authoritative; CSV files are convenience tables. Completed-process records
are in matrix_job, overview_job, bundle_display_index_retry_job, extra_views_job,
and final_display_job. bundle_acceptance.json is written only after all core
panels and two half refits succeed. Final payload hashes are separately indexed.

## What ordering means

Each window's rank is its median MEASURED hard-projector s over retained frames.
Exact ties use canonical state_id. Both directed-matrix axes use precisely the
same122-index permutation. The old31/26 chart labeling and launch order are not
used as a physical ordering. New ranked neighbors are recomputed from the
actual new pair identities; old neighbor values are never merely permuted.
Every pair CSV records both canonical IDs and both measured medians.

Statistical arrays remain in original history/native-time order. Autocorrelation,
first/last5ps summaries, bootstrap chunks and early/late halves never sort time
by progress. The raw-distance/CV scatter uses globally sorted actual per-frame
s FOR DISPLAY ONLY; the135200-row source/weight arrays remain untouched.
Binned population plots use the already frozen ascending actual-s bins; no
window number, launch order, movie index or concatenated simulation clock is
substituted for progress. Empirical10–90% ranges are NOT confidence intervals.

## Historical versus full-coverage raw histogram diagnostic

The latest stored qualified raw3CV grid was in
analysis/continuous_window_20261126/continuous_20ps_analysis.json. It is preserved
exactly for historical comparability; some current windows are entirely outside
it. Out-of-grid mass is explicitly reported, with ALL retained frames as the
denominator and no renormalization of cropped samples.

A separate current-full-coverage diagnostic extends only uniform grid bounds,
retaining original cell widths, aligned origins and every old edge. It covers
all current observations to floating-point precision. It is labelled separately
and must not be treated as an unchanged-historical-grid trend. Both grids and
all121 pair values are in ranked_neighbor_metrics.json. Neither histogram
intersection nor good directed MBAR overlap establishes unbiased PMF precision.

## Inventory and verification

Superseded106-history overlap and100-history distance publications remain
historical evidence; this current bundle covers all122 histories. Primary PMF,
fixed s/BGP/physical/2D bin/reference definitions and the existing conditional CI
were already correctly defined independently of window display order. They are
not refitted for a display permutation. Existing conditional200-refit5ps-block
CI continues in its separate job; this bundle launches no extra bootstrap.
Exactly two additional fits are the existing qualified within-lineage temporal
half sensitivity, using matched chronological halves independently in each
history. These are not a convergence certificate.

Checks:11 focused core tests passed with100% ordering/reindex/pair/grid/half-index
coverage, plus one real122-window JSON-list plotting-boundary regression. Ruff
passed for new modules. NativeCSV hashes, all five-distance/threeCV identities,
exact135200-row q equality and native timestamp continuity verified. Directed
matrix inverse roundtrip, rowsums, eigenvalues, median monotonicity and full122
permutation checked. Fullpoint JSON, weights, dataset and source metadata must
remain byte-identical; acceptance stores their hashes.

The first bundle attempt failed at a list-to-numpy-permutation DISPLAY boundary
before any half refits; its source/job evidence is retained. A separate fixed
retry completed that boundary and was regression-tested. Original fully labelled
matrix and all executed source snapshots are retained. No sampling workers were
stopped, no chemistry/method changed, and no convergence claim is made.
