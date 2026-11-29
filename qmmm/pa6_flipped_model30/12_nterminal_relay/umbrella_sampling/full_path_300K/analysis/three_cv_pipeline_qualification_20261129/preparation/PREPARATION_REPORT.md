# Joint three-coordinate target preparation — 29 November 2026

Prepared **28 histories**, without launching MD or changing the current 24-window campaign. The lead approved two narrow ribbons resolving the early activation discontinuity and the HG1-owner branch at the existing bridge. This tests conditional mixing; global connectivity is an acceptance result, not an assumed property of the grid.

## Exact targets

Coordinate order is `(q_acyl, q_act, q_del)` with Amber native no-half coefficients `(25,50,25)` kcal/mol/Å². At 300 K the harmonic standard deviations are `(0.1092,0.0772,0.1092)` Å. Activation spacing 0.2 Å gives an ideal one-dimensional adjacent Gaussian intersection near 0.195; the early ribbon's small orthogonal shifts reduce this slightly. Physical free-energy curvature can change actual overlap.

| Ribbon | q_act (Å) | q_acyl (Å) | q_del (Å) | Seed owners |
|---|---:|---:|---:|---|
| activation | -0.90 | -2.350000 | -2.70 | OG1 |
| activation | -0.70 | -2.294444 | -2.75 | OG1 |
| activation | -0.50 | -2.238889 | -2.80 | OG1 |
| activation | -0.30 | -2.183333 | -2.85 | OG1, Nα |
| activation | -0.10 | -2.127778 | -2.90 | OG1, Nα |
| activation | 0.10 | -2.072222 | -2.95 | OG1, Nα |
| activation | 0.30 | -2.016667 | -3.00 | OG1, Nα |
| activation | 0.50 | -1.961111 | -3.05 | Nα |
| activation | 0.70 | -1.905556 | -3.10 | Nα |
| activation | 0.90 | -1.850000 | -3.15 | Nα |
| bridge | -0.90 | -0.500000 | -1.15 | OG1 |
| bridge | -0.70 | -0.500000 | -1.15 | OG1 |
| bridge | -0.50 | -0.500000 | -1.15 | OG1 |
| bridge | -0.30 | -0.500000 | -1.15 | OG1, Nα |
| bridge | -0.10 | -0.500000 | -1.15 | OG1, Nα |
| bridge | 0.10 | -0.500000 | -1.15 | OG1, Nα |
| bridge | 0.30 | -0.500000 | -1.15 | OG1, Nα |
| bridge | 0.50 | -0.500000 | -1.15 | Nα |
| bridge | 0.70 | -0.500000 | -1.15 | Nα |
| bridge | 0.90 | -0.500000 | -1.15 | Nα |

The early ribbon spans the measured lower/upper-bin coordinate neighborhood: q≈(−2.378,−0.881,−2.681) to (−1.821,+1.077,−3.148) Å. End centers interpolate conservatively within this region. The bridge ribbon uses q_acyl=−0.5,q_del=−1.15 Å, the same center used in the independent native three-RST force preflight. Existing two-CV q_del ladders may provide orthogonal connections; adding a uniform three-dimensional grid is not justified before measuring the mixed overlap network.

## Native seed evidence and schedule

`plan.json` is authoritative. `seed_inventory.json` screened 445 local accepted MD restart boundaries; copied preflight bridge restarts add two receipt-verified opposite-owner seeds. Each selected restart is real native output. Its measured three coordinates agree with the matching final native CSV row within 10⁻⁴ Å, and independent restart geometry confirms the intended HG1 owner. Source restart/receipt/CSV paths and SHA256s remain in each target's lineage; immutable copies are in `seed_assets/` and execution seeds in `joint_controls/`. Nearest seeds minimize ΣkΔq² within the declared owner class. No coordinates were fabricated or proton identities changed.

Initial bias energies extend to 55.04 kcal/mol. Every target uses explicit 1 ps excluded approach stages when needed; adjacent imposed center displacements have ΣkΔq²≤2 kcal/mol based on the measured starting coordinate. This is a bound on center displacement, not a promise about fluctuating instantaneous energy. Five 1 ps native equilibration stages follow, then three 5 ps native production blocks. Total preparation: 42 ps ramp + 140 ps equilibration + 420 ps production. Discard the first 5 ps production once per history; retain all original production output. No proton-owner censoring or permanent owner restraint is introduced.

`queue.json` prioritizes all 16 central paired histories, then outer centers. Its original worker count is deployment metadata only; the lead owns the final measured host schedule. Neither the scientific input files nor the runner impose a concurrency limit.

## Implementation and verification

New `relay_joint_prepare`, `relay_joint_runtime`, and `relay_joint_portability` modules reuse the existing validated native stage builder, engine runner, SCC acceptance, frozen-boundary checkpoint and stage-specific diagnostics. The isolated runtime follows the existing corrective direct-runtime approach. The analysis agent supplies the generalized three-CV restraint/CSV/parity implementation. Existing production inputs and runtime modules were not edited by this preparation.

11 focused pytest tests passed; coverage is 93% preparation, 94% runtime, 98% portability (94% combined). Tests verify three unique native RST records and all six coefficients, retained physical controls, excluded energy-bounded ramps, exact native budgets, frozen input hashes, stage-specific bias diagnostics, explicit failure receipts, and immutable path retargeting. Ruff passed. Production seed parity was checked independently against actual restarts. The build's first invocation failed because PYTHONPATH omitted src; it was corrected explicitly and the successful retry is journaled. A lint-only unused import was removed after the tests passed.

## Deployment and scientific gates

The lead must freeze the full imported source package and pin that manifest; the local preparation initially pins only its two entry modules. `retarget_prepared` accepts that full local snapshot manifest and writes a new remote configuration, sidecar, and deployment plan. It preserves the local prepared hash and original plan hash and changes no native payload bytes. Remote project root is `/data/jpc/projects/covalent-enzyme-design`; runtime root remains `/data/jpc/code/ambertools26/venv`. The remote verifier must pass before execution. Root owns host qualification, source freezing, scheduling and launch.

Process acceptance, chemical retention, geometric acceptance and sampling convergence remain separate. Every stage must pass native process/SCC/finite-temperature/frozen-boundary checks and all three native CV plus summed-bias parity. Inspect proton inventories and chemical states without censoring. Reconstruct using the qualified mixed two/three-CV matrix, one fixed 5 ps production discard, measured global connectivity and central opposite-start conditional/time-block agreement. Completion of 15 ps does not establish equilibrium or a validated activation barrier. Preserve disconnected or trapped branches as conditional evidence.
