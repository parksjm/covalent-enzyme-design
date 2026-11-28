# Supplemental production discard sensitivity — 28 November 2026

This is a diagnostic, not a primary-profile replacement. Production follows
actual equilibration; the analysis does not establish that early production
frames are either equilibrated or invalid. The original 57 windows retain the
same initial 5 ps discard through 80 ps, in exactly the original checkpoint 062
order. No native MD, accepted inventory, CV, histogram edge, E–S reference,
frame censor or smoothing rule changed.

| Curve | Supplemental production retained | Histories | Frames | Maximum, kcal/mol |
|---|---|---:|---:|---:|
| A: Recommended discard | Prespecified initial 5 ps discarded per history | 100 | 97,100 | 26.50534 |
| B: All supplemental production | All 15 ps grid 33 and 30 ps old 4+mix 6 | 100 | 101,400 | 26.53133 |
| C: Including six new targeted runs | B plus exact first 5 ps new 6 | 106 | 102,000 | 26.54326 |

All maxima remain at s=0.6875. B and C are full global MBAR refits using native
cross-bias energies, not importance corrections with fixed old offsets. B uses
the qualified A 100-state offsets solely as a numerical initializer after exact
state-order matching. C 106-state initialization is cold. Native acceptance,
source hashing and independent Amber bias/CV parity are unchanged. Exact original
main sources/hashes and source/environment snapshots are recorded in `job/`
and `input_acceptance.json`. There are no computed CIs for these curves.

`discard_sensitivity_overlay.png/pdf` gives the full profile and a readable
early panel (s 0–0.35, −0.8–12 kcal/mol). The original fullscale render and images
are retained separately. `overlay_bins.csv` preserves all unsmoothed histogram
PMFs, counts, weight ESS and largest-frame fractions. `local_bin_diagnostics`
JSON/CSV reports exact declared bin centers, physical q distributions, transverse
spreads, lineage fractions and tracked-hydrogen raw/weighted ownership. Spreads
are empirical population descriptors, not confidence intervals. Weight ESS is
not an independent, autocorrelation-corrected configuration count.

At s=0.1625, A already has 5,662 frames and ESS 696.1; C has 5,909 and 819.0.
At s=0.2375, B→C ESS rises 13.30→116.64, with 61.20% C weight from the new 6.
At s=0.2625, B→C PMF changes 3.120→2.026 kcal/mol but ESS 2.77→2.04.
One new center 02 dominant-ES history contributes 77.27%, and one frame 69.52%.
Its q=(-2.297193,-0.918240,-2.360094) Å and transverse distance 1.873 Å show
that the new dominant weight reaches a more negative q_acyl tail than the old
influential q†=(-2.001763,-0.813776,-2.382732) Å. It lies outside the±0.15 Å
q† box along q_acyl. Merely increasing raw geometric visits does not remove
this tail/state-weight sensitivity. C contains 37 q†-box frames (A 7/B 12),
including 25 from the new 6; the earlier frozen 70 ps count 2 belongs to a different
analysis horizon and is not the current A count.

At s=0.2875, C improves ESS to 4.72 but its largest frame still contributes 38.99%
and one history 46.07%. About 88.22% of raw C observations assign HG 1 nearest
Nalpha, whereas 99.9983% of weight assigns it nearest OG 1. This raw/weighted
mixture persists. The substantial contrast between well-supported s 0.16 and
poorly supported s 0.26/0.29 argues against calling every early ripple a generic
lack of saved frames or promising that undirected longer sampling will smooth it.

The existing initial-branch physical q_act projection changes only modestly
(for q_act=-0.85 Å, A/C 0.919/0.966 kcal/mol; -0.75 Å,1.889/1.914).
Its explicit condition is -2≤q_acyl<-0.8 Å, which excludes the new dominant
q_acyl=-2.297 Å frame. It is a conditional branch diagnostic, not proof that
the full physical ensemble or projected profile is repaired. Both that curve
and the unconditioned physical q_act projection are preserved in the diagnostic
JSON and per-variant point reports.

Supported next step: evaluate the already planned post-discard paired-start
common 10/15 ps checkpoints, focusing on effective weight/lineage support and
the joint q_acyl/q_del tails. Persistent start/tail disagreement would support
a targeted coordinate/bias review. This diagnostic alone justifies neither
changing the primary discard nor adding unspecified windows.

Verification:7 real-native loader tests pass; default 5 ps results are exactly
the last 200 rows of the corresponding 300-row discard 0 view, with identical
native parity proofs. Exact 5 ps new-history prefixes retain 100 native frames
and 99 independently evaluated bias observations per block. Modified-function
coverage: checkpoint receipt selection 100%, cohort loader 86.1%; whole inherited
module 50% because untouched older frozen 45/pooling functions were not exercised.
Ruff checks passed. Original-primary artifacts and running simulations remain
unchanged. All outputs are in this new diagnostic child.
