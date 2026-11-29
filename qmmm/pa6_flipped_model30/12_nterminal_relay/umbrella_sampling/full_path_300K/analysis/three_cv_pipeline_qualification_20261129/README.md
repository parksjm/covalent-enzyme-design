# Targeted three-coordinate relay sampling — 29 November 2026

The PI authorized qualification and launch. All 28 histories started in
individual tmux sessions: Verbena 16, Azalea four, DGX eight physical cores
(2–9; zero GPUs). Existing simulations were not signalled. This validates an
execution/analysis pipeline, not PMF convergence or a kinetic barrier.

- `analysis/`: mixed two-/three-CV native bias, loader and bootstrap proofs.
- `preparation/`: exact 20-center/28-history plan, accepted seed identities,
  immutable MDIN/RST inputs and initial proton-inventory checks.
- `runtime/`, `runtime_azalea/`, `runtime_azalea_canaries/`,
  `runtime_bsd_a100/`: actual host/dependency pins, force parity and MD canaries.
- `real_block_diagnostics_qualification_verbena/`: actual native canary passed
  the frozen production diagnostics/receipt/loader chain without manual CSV edits.
- `deployment/`: host configurations, assignments, launch script and live-process
  startup evidence. The DGX-only wrapper refuses the next stage if free disk
  space is below 15 GiB, retaining all completed data.
- `controller/run_20261129/`: exact baseline, 52-worker registry and bounded
  automatic collection. First 5 ps production is discarded once; common 10/15 ps
  checkpoints combine 122 baseline and 52 corrective histories (174 total).

Preparation and launch entry points are `scripts/run_relay_joint.py` and
`scripts/run_nyl12_job.py`; explicit transfer and host launch reproduction is
retained in `deployment/transfer_host.py` and `launch_assigned.py`. Transfer
refuses an already deployed prepared configuration. Do not rerun launched labels:
continuations require separately reviewed checkpoint records and new attempts.

Native trajectories, full-system topology/restarts, large numerical arrays and
complete frozen import copies remain on the execution hosts/Violet archive.
The repository retains their hashes, input/configuration sources and acceptance
records. Frozen package files identical to tracked `src/` are not duplicated
in Git; the full deployment copy and its manifest remain on disk unchanged.

Tests: 47 analysis, seven prospective collection, 11 preparation/runtime and six
controller checks passed. Full project suite: 3,407 passed, 17 skipped, two
pre-existing stale download mocks failed; the fixtures were corrected and 29
related tests passed afterward. New core coverage is 88.8–94%; controller 87%.
Orchestration-script coverage was not measured; native and process checks are
retained separately.
