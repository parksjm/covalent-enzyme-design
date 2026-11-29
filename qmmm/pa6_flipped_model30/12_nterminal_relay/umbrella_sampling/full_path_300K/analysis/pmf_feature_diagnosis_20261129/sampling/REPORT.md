# Frozen relay-US sampling diagnosis — 29 November 2026

**Recommendation:** retain the current campaign and the physical method. Treat
the early roughness as unresolved structure within the E–S ensemble, and the
0.5375 local maximum as a projection-sensitive feature. Neither establishes a
new chemical intermediate. The strongest actionable sampling defect is distinct:
identical activation biases retain different delivery-coordinate conformations
from opposite starts. A small prospective grid that directly controls this
orthogonal motion is scientifically motivated; adding trajectories merely to
flatten the projected curve is not.

## Evidence and interpretation

All 122 frozen histories and 135,200 retained observations were used unchanged.
All 1,474 native CSV hashes and their exact retained-frame three-CV arrays
match the frozen dataset. The existing global MBAR weights are reused: **zero
new MBAR fits, zero new MD launches** were made for this diagnosis.

| Region | Weighted physical inventory | Interpretation |
| --- | --- | --- |
| s=0.0625–0.2625 | HG1 remains on OG1; C–N remains approximately 1.37 Å. At s=0.1125 and 0.2625, C–OG1 averages 2.525 and 3.532 Å, and Nsub–HG1 3.144 and 4.284 Å. | Different reactant geometries map onto the early profile. This is not another proton transfer; structural/water/angle data are needed before naming a distinct metastable reactant basin. |
| s=0.5375 | HG1 on Nterm; Nterm–HG1=1.035 Å; C–OG1=1.654 Å, C–N=1.565 Å. Nterm–H1/H2=1.032/1.101 Å. | Contact inventory is consistent with the neighboring Nterm-protonated adduct region. |
| s=0.5875 | Same HG1 owner; Nterm–HG1=1.070 Å; C–OG1=1.686 Å, C–N=1.536 Å. Nterm–H1/H2=1.034/1.080 Å. | The local dip does not introduce a different tracked-proton state. |

The coordinate expert independently identified a 155° reference-path reversal
at s≈0.5378 and removal of this local maximum with the previously fixed BGP
projection. That geometrical result, together with continuous chemical inventory,
is stronger evidence for a coordinate-density effect than a second chemical
barrier. It does not prove that the underlying free-energy landscape is flat.

At s=0.5375, activation_full_031 supplies 54.7% of the bin's weight. The largest
single observation supplies 7.98%, from activation_full_030 at production
7.45 ps; other large observations are spread across independent histories and
late times. Thus the bin is not a lone-state/lone-frame invention, but its
weight ESS≈112 remains conditional support rather than independent sample count.

Nine labile hydrogen identities are tracked by the native CSV. H13906 remains
on Nterm in every frame. H13907 changes nearest owner in nine frames with total
unbiased weight ≈5.23×10⁻²⁰. Every other tracked hydrogen except HG1 retains its
original owner. This inventory does not support hidden loss of an original
N-terminal proton as the explanation of the 0.55 feature. Native CSVs do not
contain water geometry, attack angles, or contacts for all QM hydrogens; those
claims are outside this diagnosis.

## Direct evidence of incomplete orthogonal mixing

Each row compares independent original/late starts under exactly the same
q_acyl/q_act bias. Supplemental histories retain 25 ps after the fixed discard.
The displayed histogram intersection uses a common 0.1 Å q_del grid; the
authoritative JSON also reports sensitivity at 0.05 and 0.2 Å.

| Bias center q_acyl/q_act (Å) | Original-start q_del median [10%,90%] (Å) | Late-start q_del median [10%,90%] (Å) | Histogram intersection |
| --- | --- | --- | ---: |
| A026: −0.4838174854 / 0.9264684735 | −1.089 [−1.362,−0.875] | −2.636 [−2.932,−2.211] | 0.032 |
| A028: −0.3319869497 / 1.0759695073 | −0.955 [−1.180,−0.768] | −2.808 [−3.073,−2.318] | 0.000 |

The main 100 ps trajectories change from the near to the far branch, but do
not demonstrate repeated bidirectional exchange. Their median q_del values
are −2.607 and −2.510 Å. q_act remains near its target while q_acyl also shifts,
so the unrestrained rearrangement couples to the acyl approach. This is an
orthogonal conformational sampling issue with the same HG1-on-Nterm inventory.

Matched-bias MBAR offsets are exactly identical, as required algebraically for
identical bias energies. This does **not** establish equilibration: the raw
biased marginal distributions remain different. No fixed-weight omission
analysis is presented as an MBAR sensitivity refit.

Earlier pairs at q_acyl=−2.0 have q_del median offsets of 0.23–0.30 Å and
histogram intersections 0.54–0.69. Attack-tail pairs have intersections
0.41–0.86. These suggest smaller residual start dependence, but are distinct
from the large A026/A028 defect and do not establish chemical intermediates
at s<0.3. Some early histories cross separated ranges of projected s while
retaining the same proton/contact inventory.

## Five-ps block adequacy

A026/A028 main-history q_del autocorrelations at lag 5 ps are 0.55/0.74.
Initial-positive-pair integrated correlation times are approximately 6.0/12.6 ps;
these are descriptive estimates for histories with substantial drift, not
validated stationary relaxation times. The observed block-mean variance
inflation grows from 83/93 at 5 ps to 162/196 at 10 ps and 305/399 at 20 ps.
There is no block-length plateau at 5 ps for these modes. A031 q_del has a
short integrated estimate ≈0.041 ps and lag-5-ps correlation near zero, although
its few long-block means still carry limited statistical resolution.

The completed 200-refit conditional 5 ps bootstrap remains a valid record of
its stated resampling calculation; it cannot capture absent basin transitions
or certify overall equilibration. No second bootstrap was run here. A blanket
increase to 10 ps blocks cannot be applied to every short frozen history while
retaining the current minimum-two-chunks rule. Better sampling is the priority.

## Operational basin definitions and integrated populations

`chemical_masks.npz` preserves frame-aligned masks. Resolve HG1 only when its
nearest donor among OG1/Nterm/Nsub is closer than 1.3 Å and at least 0.15 Å
closer than the second donor. Use a 1.8 Å C–OG1/C–N contact cutoff; retain an
explicit other/ambiguous class. These are geometric contact inventories, not
electronic bond orders. `basin_population_sensitivity.json` varies contact
cutoffs 1.7/1.8/1.9 Å and proton cutoffs 1.2/1.3/1.4 Å.

At the central definition, integrated unbiased masses are E–S contact
0.07326010, delivered-acyl contact 0.92673990, activated nonadduct
2.42×10⁻¹⁰ and NtermH adduct contact 2.14×10⁻¹⁸. These whole-pool conditional
integrals are distinct from projected density heights. They do not establish
equilibrium thermodynamics of an isolated conformational basin, rate constants,
or convergence of the product/reactant balance. Geometry-only subdivisions of
the early E–S conformations would need structural validation and threshold
sensitivity before physical naming.

## Bounded prospective follow-up

Before seeing new results, the lead fixed q_acyl=−0.50 Å and q_del centers
−2.65, −2.40, −2.15, −1.90, −1.65, −1.40, −1.15, −0.90 Å, with two distinct
original/late start families, k=25 kcal mol⁻¹ Å⁻² for both native CV restraints.
The native energy convention is kΔq², so the ideal thermal standard deviation
is 0.109 Å at 300 K. Actual overlap, q_act/proton retention, structural
retention and opposite-start agreement must be measured. The aim is to test
and connect the missing orthogonal conformations, without targeting a desired
PMF shape or assuming that all local humps must disappear.

`candidate_seed_frames_refined.json` records all 16 candidate global indices,
native source aliases, CSV hashes, trajectory frame numbers, actual three CVs,
tracked-proton checks and starting bias energy. The most displaced original
seed has q_del=−2.113 for target −2.65; the most displaced late seed is −1.3705
for target −0.90. The lead requires ramps in increments ≤0.25 Å across five
1 ps equilibration stages, with the final two ps fixed at target; other seeds
use five fixed equilibration ps. Production remains separate and excludes its
first 5 ps exactly once. Ten production ps permit a point estimate; fifteen
are required for two retained 5 ps blocks under the current CI eligibility rule.

Do not substitute these new two-CV biases into an old q_acyl/q_act-only collector.
Every accepted old/new observation must be cross-evaluated against all actual
old/new feature-named native biases, with explicit count/bounds/connectivity
validation and no silently dropped histories. Retain both fixed projections.
No production MD was launched by this sampling expert.

## Evidence and verification

- `source_hashes.json`: all frozen inputs, analysis sources and 1,474 native CSVs.
- `features.json`, `windows.json`, `same_bias_pairs.json`: full numerical evidence.
- `tracked_H_inventory.json`, `native_extra_arrays.npz`: native proton checks.
- `same_bias_chronology.*`, `same_bias_histograms.*`, `block_length_diagnostic.*`:
  chronological, matched-duration and block-resolution evidence (PNG/PDF).
- `job/`, `seed_job/`, `seed_refined_job/`, `plot_job/`: persistent scripts,
  explicit environments, hashes, logs and zero-exit-status records.
- Three numerical-core tests passed with **100% measured core coverage**;
  two mapped-geometry/triclinic-image tests passed. Ruff passed. Wrapper and
  orchestration coverage is not measured. No dependencies were added.

The first remote export explicitly rejected an orthorhombic assumption before
writing a seed. Its source/job are retained. The corrected attempt uses native
109.471219° cells via the installed ParmEd vector conversion and a 27-image
minimum-distance check. All returned seeds must preserve the 104,922-atom
topology, native frame/time/CVs/box, and the exact 100,757 fixed-atom exterior.
Its acceptance is recorded separately from this sampling diagnosis.

## Completed seed handoff and unattended follow-through

All 16 bridge seeds were exported from native Geranium trajectories, returned
to `../corrective/seeds/`, and independently verified locally. The receipt is
`../corrective/seeds/bridge_return_acceptance.json`; the complete native source
map is `bridge_export_manifest.json` beside it. All 104,922 atoms and the native
truncated-octahedral box are retained. Every seed has **exactly zero** fixed-atom
and box difference from the common reference; no restoration was required.

The source-pinned diagnostic sidecar is running once in tmux
`relay_qdel_sidecar_20261129`; its artifacts are under `sidecar/run_20261129/`.
It returns compact native evidence every 300 s, verifies accepted geometry after
each completed equilibration stage, and stops on explicit worker, analysis,
transport or hash failure, or after 72 h. Its first return check succeeded with
20 workers registered and no terminal failures; accepted geometry was still
pending. The native MD launch is managed by the lead and corrective agent.

Before the first new pooled point, the sidecar requires a separate immutable
24-worker registry, including four approved confined-support controls. It then
uses the frozen 122-history/135,200-frame baseline plus every registered new
history: **146 bias states**, with all named-bias cross energies recomputed.
It preserves the once-only production discard, permits a 10 ps point without
CI, and computes the 15 ps point and 200-refit conditional 5 ps-block intervals
using both existing fixed projections. No primary aliases are promoted, and
sampling/stationarity remain explicitly unestablished.

Ten sidecar behavior tests passed; measured coverage is 94% for collection,
94% for checkpoint logic and 81% for monitoring (89% aggregate). Ruff passed.
The preparation wrapper's coverage was not measured. The runtime pins 346
source/input digests and explicitly records CPU-only execution. Three separate
initialization stress refits were assigned to the coordinate expert; this
sampling expert did not launch duplicates.
