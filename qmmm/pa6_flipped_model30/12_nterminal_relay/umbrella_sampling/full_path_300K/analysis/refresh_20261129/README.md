# Relay PMF refresh — 29 November 2026

Publication: `relay_pmf_all_supplemental_20261129.png` and `.pdf`.
Exact frozen selection: `selection.json`; native mirror hashes: `native_inventory.json`.
Authoritative dataset/request/proofs: `dataset.npz`, `analysis_request.json`, `sources.json`.
Fitted weights/overlap: `weights.npz`, `point.json`; numerical summary: `summary.json`.

All122 independent histories included;135200 retained frames (6760ps).
Main57:100ps each. Old4:30ps each. Grid33:24×30ps +9×25ps.
Mixing6/boundary6:30ps each. Attacktail12:one20ps +eleven15ps.
New delivery4:15ps each. Total accepted production7370ps; fixed5ps discard
once for every independent history. All listed supplemental cohorts are included.
Native two-CV parity, source hashes, shared Hamiltonian and temperature validated.
Estimator, fixed bins, reference(s=.0125), and projection unchanged; no smoothing.
Global overlap connected; spectral overlap scalar0.00294424.

Point maximum26.671827kcal/mol at s=.6875 relative to the fixed reference.
This is a conditional PMF estimate, not a converged barrier claim.
See `support_by_history.json` and `delivery_sampling_diagnostic.json`:
new delivery histories mainly visit s≈.89–.91, with no contributions at
.7625/.7875 and one highly dominant frame at.8125. Continue authorized15→30ps;
more time alone is not evidence this support defect will disappear. A subsequent
bounded proposal should assess bias-coordinate/center coverage of the observed gap.
No new sampling launched and no active sampling stopped by this refresh.

Current plot deliberately has no CI. Exact current conditional200-draw5ps-block
warm-started global MBAR bootstrap is active in tmux
`relay_complete122_ci_retry_20261129`, two CPU workers; startup/import and worker
processes verified. It will publish bootstrap JSON and a separately named CI
PNG/PDF on completion. These intervals remain conditional pointwise95%, not
simultaneous intervals or proof of sampling convergence.
Initial CI attempt failed on an incomplete overlay package; retained as
`ci_source/` and `ci_job/`. Complete-package retry is separately retained.

Checks: point process exit0,122 unique independent histories, no duplicate physical
production CSVs, full source/receipt hashes and native-bias parity passed; PNG
visually inspected. No project code changed. Full test suite/coverage not run for
this isolated data/plot refresh; new orchestration coverage is unmeasured.
Original sources and initial plot versions preserved. `payload_sha256.json`
records final checkpoint file identities; ongoing CI/job logs are excluded.
