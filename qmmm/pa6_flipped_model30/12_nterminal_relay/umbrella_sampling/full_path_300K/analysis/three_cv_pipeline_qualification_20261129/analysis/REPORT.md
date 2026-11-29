# Mixed two/three-coordinate relay analysis qualification

Analysis qualification **PASS**. No MD was launched by this qualification, no
new three-coordinate production data exists in this evidence pool, and no
sampling-convergence or barrier claim follows.

- Actual mixed cross-energy matrix: **123 × 139,202**, finite. This combines all
  **122 accepted historical histories / 139,200 frames** with the two retained
  native three-coordinate zero-step snapshots. The last row is the unique
  three-restraint diagnostic bias, with native `E = Σ k Δq²` and Amber tails.
- All 122 historical matrix rows and restraint text are **bitwise/exact equal**
  to the retained pre-edit implementation, including evaluation on both new
  snapshots. Accepted native self-energy parity was rechecked on one retained
  100-frame block per historical lineage: **12,078 evaluated frames**, retaining
  the explicit missing terminal-native-observation masks.
- Three-coordinate native energy errors are **2.8908120e-5 / 1.3883655e-5
  kcal/mol**, below 0.00011. Full native Cartesian force qualification is the
  separate preflight receipt embedded in `native_matrix_acceptance.json`.
- **47 focused tests pass**; **7 prospective collection/checkpoint tests pass**;
  Ruff passes. Bias/compact-loader coverage is **88.83%** (94% / 82%).
- Synthetic native-like DUMPAVE values pass the real diagnostic CSV writer,
  immutable receipt loader, native parity checker and mixed registry collector.
  Opposite-start duplicate biases remain distinct histories. Exactly the first
  production 5 ps is discarded once per history; later blocks survive.
  **200 actual MBAR circular-block refits** use all four synthetic mixed-bias
  lineages with their original 200-frame counts. This tests implementation,
  not chemical mixing, correlation adequacy, or new production populations.

## Stable interfaces

`RelayBiasWindow` accepts exactly two or three distinct supported feature names,
with explicitly matched center and force-constant lengths. Defaults and pair
restraint order are unchanged. `_read_dumpave(path, cv_count=3)` requires step
plus exactly three emitted CVs. The diagnostic writer emits native_cv_3_A
without manual CSV edits; the compact loader accepts only ordered pairs/triples.

For a **new frozen controller only**, copy the unfrozen
`sampling/sidecar/collection.py` and `checkpoint.py`, plus the qualified package.
Call `checkpoint.run_registry_checkpoint(registry_path, frozen, output, horizon)`.
The registry retains `cohorts`, `expected_workers`; each cohort has `prepared`,
`sha256`, `workers`, `labels`, and explicit `feature_names` for triples.
Add `baseline_sha256` with exactly `sources.json` and `weights.npz` identities.
The frozen baseline contains all intended old states and exact q/counts arrays;
state metadata includes retained_frames and production_horizon_ps. The registry
binds that precise baseline and does not discover or truncate a changing pool.
`horizon` is a common 10 or 15 ps production prefix of the new registered cohort.
At 10 ps no bootstrap is eligible; at 15 ps each new history retains two 5-ps
blocks. Source hashes, state IDs, old/new counts and baseline horizons enter the
new result. Root owns freezing the latest accepted 122+24 pool before adding 28.

The existing frozen `sidecar/run_20261129` controller and all native inputs were
left untouched. Future baseline selection must explicitly include eligible
current 24-history data and document any horizon differences. This receipt
qualifies analysis machinery; intended-host native MD canaries and deployed
source identity remain separate launch gates controlled by the lead.

`before_sources` is retained as the exact scientific legacy-comparison source,
not a disposable backup. `native_job` contains process status, inputs and logs;
`native_matrix_acceptance.json` contains full per-lineage native checks.
