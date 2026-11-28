# Frozen evening relay support audit — 28 November 2026

Input: immutable `checkpoint_062_main80ps_supplement43`, 100 independent
histories, 92 distinct bias potentials, 97,100 retained frames. All 57 original
histories are analyzed through common 80 ps (85,500 frames); all 33 corrective
grid histories through 15 ps (6,600); old four targets through 30 ps (2,000);
old six Geranium mixing checks through 30 ps (3,000). One initial 5 ps discard
is applied per continuous history. Current native workers were not changed.

`run_distances.py` verifies source CSV hashes and all three direct-distance/CV
identities, exact retained counts, contiguous 0.05 ps sampling and exact pooled
q row order before emitting plots and tables. Distance bands are weighted
empirical 10–90% distributions, never confidence intervals. Independent
history traces remain separate. Full/early plots use Å throughout.

| s | frozen70 weight ESS | current80 weight ESS | current largest frame | interpretation |
|---|---:|---:|---:|---|
| 0.1625 | 508.3 | 696.1 | 0.55% | Grid contributes 30.80%, up from 22.28%; weighted physical medians remain stable. |
| 0.2625 | 1.07 | 1.71 | 74.20% | Still dominated by grid3_03 at production7.60ps, transverse1.670Å. |
| 0.2875 | 5.88 | 2.72 | 51.62% | New dominant grid3_06 frame11.70ps, transverse1.864Å; support worsens despite more frames. |
| 0.6875 | 426.9 | 450.1 | 2.52% | Old six checks contribute19.14%; original57 contribute80.86%. |
| 1.0125 | 65.0 | 22.8 | 13.71% | Old four targets contribute57.92%; only3.08 effective histories by weight. |
| 1.0875 | 7.41 | 8.44 | 21.86% | 97.86% comes from one old target history. |

These ESS values measure weight concentration; they do not count independent,
autocorrelation-corrected samples. Group shares condition on the full fitted
pool and are not leave-group-out refits. No expensive new exclusion fits were
launched. The overlap graph is connected. Its weakest maximum-spanning-tree
edge rises from 0.01775 to 0.02933 (grid 1_09–main A019), while other weak grid edges
remain; global connectivity does not resolve local weight concentration.

At s = 0.2875, 89.13% of raw frames place tracked HG1 nearest Nalpha, but99.989%
of the statistical weight puts it nearest OG1. Weighted median OG1–C3.453Å,
C–N1.429Å and OG1–HG1 1.065Å describe an early nonacylated branch despite its
projected s. This strong raw/weighted mixture and large transverse displacement
argue against interpreting the early feature as a well-sampled intermediate.
At s = 0.6875, median OG1–C1.469Å, C–N1.817Å, Nalpha–HG1 1.180Å and
Nleave–HG1 1.522Å are consistent with the existing TS-like ensemble; distance
geometry does not certify a PES saddle. Product-end medians at s = 1.0125 are
OG1–C1.347Å, C–N2.898Å, Nleave–HG1 1.030Å, with HG1 assigned to Nleave.

Pooled maximum changes26.2800 → 26.5053 kcal/mol at s = 0.6875. Original57-only
maxima at65/70/75/80 ps are 26.0718/26.1239/26.2388/26.3261. At 80 ps, the
original-only early/late maxima 25.6900/27.0081 differ by 1.3180kcal/mol.
Available original-only conditional pointwise intervals remain distinct from
pooled uncertainty; the full evidence is retained in `support_summary.json`.

**CI gate correction:** inherited current-checkpoint `POINTONLY-one5 pschunk`
metadata is stale. Actual counts are1500×57,500×10 and200×33; every history now
contains at least two complete retained5 ps chunks. `pooled80_uncertainty/`
recomputes exact frozen point/weight parity and runs the validated200-replicate
paired global-MBAR bootstrap for5 ps and2.5 ps blocks on two CPUs at nice15.
`pooled80_vs70_point.png/pdf` is immediately available; conditional-CI files
appear after completed fit groups. Only two retained5 ps chunks per new grid
history remain a substantial limitation. These are conditional pointwise
intervals, not simultaneous bands, global-barrier uncertainty or ergodicity
proof. The point and source metadata are never overwritten.

## Six NEW Geranium boundary histories, excluded first5 ps diagnosis

All six have an accepted first5 ps production block. Each has validated SCC
history, CSV/process hashes and direct three-CV identities; accepted native
receipts and source-host records are retained in
`new_boundary_accepted_inventory.json`. Six native sander engines were running
at 99.9% CPU on Geranium at 22:52 UTC. `geranium_native_health.txt` records native
working directories and process identities. The common10 ps monitor still waits.
There is no SCC failure inference from a normal converged marker.

Within±0.15Å in every coordinate around influential q=(-2.001763,-0.813776,
-2.382732)Å, the excluded 600 frames supply 25 visits across 4 histories/all 3 centers,
versus 2/82,000 retained frozen-baseline frames from one history. Dominant/original
start visits are 1/0, 10/0, 9/5 at centers01/02/03. Every new frame placesHG1 nearest
OG1. Delivery-coordinate mean differences (dominant minus original) are
-0.256,-0.446,-0.072Å. Thus the strategy reaches missing geometry but does not
yet establish initialization agreement, especially at center 02. Keep these
600 frames excluded under the unchanged burn-in policy; do not interpret raw
visit counts as equilibrium probabilities or independent events.

Next supported decisions: retain ongoing work; evaluate the predeclared common
10/15 ps paired-start checkpoints using q distributions, owners, transverse
support and weight dominance. At15 ps, actual new retained counts also permit
conditional5 ps-block sensitivity. Resolve persistent center02 delivery-state
disagreement before choosing a coordinate/bias intervention. No extra window
locations are justified by this audit alone.

Verification: reused direct-distance test: 1 passed; pooled-support tests: 11 passed;
Ruff checks passed. New scripts are analysis wrappers around validated APIs;
new wrapper coverage was not measured. No dependencies were added.

## Latest106 future milestones and observed host throughput

The new isolated `latest106/` monitor collects the latest accepted original100
inventory at each common new-boundary10/15/20/25/30 ps milestone. It reuses native
acceptance/parity loaders and removes inherited frozen-baseline horizon metadata;
output `actual_main_horizon_ps` comes from the selected main checkpoint. The
existing frozen70 sensitivity monitor remains unchanged. Sessions are
`relay_latest106_points_20261128` and `relay_latest106_ci_queue_20261128`.
Point/support milestones run first; conditional200-draw5/2.5 ps uncertainty is
queued only for initial two-block15 ps and final30 ps checkpoints, behind the
already running frozen80 CI job. Actual retained counts gate every CI fit.
All jobs use nice15, affinity CPUs0–1, one BLAS thread, five-minute checks and
72 h bounds. Six new collector-core tests passed with100% measured coverage;
Ruff passed. Source package, commands, hashes, environments and logs are retained.
The monitor is waiting normally for common10 ps accepted boundary production;
the CI queue is waiting for the upstream frozen80 uncertainty job to finish.

Accepted first5 ps production walltimes: new Geranium6 median2.679 h
(range2.674–2.683), Violet33 median6.919 h (range6.196–7.463). Geranium's observed
stages were about2.58 times faster here. Different centers/start geometries,
engine environments and concurrency prevent a controlled hardware-speed claim.
The complete per-window evidence is `observed_first5ps_host_timings.json`.
