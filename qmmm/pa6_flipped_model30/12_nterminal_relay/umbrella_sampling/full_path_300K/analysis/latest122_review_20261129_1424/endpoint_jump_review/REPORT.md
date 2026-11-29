# Why the smooth profile rises near s = 0.3

Exact latest dataset: **139,200 observations / 122 histories**. Native CSV hashes
and all three coordinates match exactly; existing MBAR weights, Hamiltonian,
153 BGP nodes and λ=56.36835607868901 Å⁻² are unchanged. All numbers below
are descriptive point estimates, not validated equilibrium or kinetic claims.

The missing interior E–S minimum and the sharp rise have distinct explanations.
The operational E–S contact ensemble has OG1-bound HG1, C–N < 1.8 Å and
C–OG1 ≥ 1.8 Å, with a resolved nearest proton donor (<1.3 Å and >0.15 Å
advantage). **90.9707% of its weighted population lies in the first smooth bin
(0 ≤ s < 0.025)**; 76.6527% lies outside the hard path at s < 0. Its smooth
median is 0.00358 (10–90%: 0.00043–0.02153). The delivered acyl contact ensemble
has 99.0666% in the last smooth bin and 96.5322% at hard s > 1. Globally,
95.0881% of the weight is outside hard [0,1]. A bounded coordinate collapses
these physical basin volumes near its limits. An interior E–S minimum is
therefore not required to appear; this is not evidence that E–S is unstable.

| BGP bin center | ΔF versus first bin, kcal/mol | Weight ESS | Maximum frame, % | Effective histories | E–S contact, % | Activated nonadduct, % |
|---|---:|---:|---:|---:|---:|---:|
| 0.2625 | 3.4334 | 546.0 | 1.03 | 8.51 | 100.00000 | 0.00000 |
| 0.2875 | 4.3757 | 199.6 | 5.04 | 7.33 | 99.99937 | 0.00043 |
| 0.3125 | 12.4442 | 142.6 | 3.93 | 1.90 | 0.00000 | 100.00000 |
| 0.3375 | 18.4642 | 92.2 | 7.81 | 2.28 | 0.00000 | 100.00000 |
| 0.3625 | 20.3216 | 113.3 | 5.88 | 5.51 | 0.00000 | 99.99679 |

The +8.0686 kcal/mol step from 0.2875 to 0.3125 coincides with a chemical change:
HG1 ownership switches from OG1 (99.99956% of the first bin's weight) to Nα
(100% in the second). Weighted median OG1–HG1/Nα–HG1 distances change
1.004/1.881 → 2.115/1.040 Å. C–N remains 1.368 → 1.357 Å and C–OG1 remains
nonbonded, 3.752 → 3.177 Å. This is proton activation before covalent addition,
not substrate cleavage. Earlier s < 0.3 also includes nonreactive rearrangement:
C–OG1 increases while the proton remains on OG1.

Coordinate distortion still matters. Median |∇q s| decreases 0.05944 → 0.01780 Å⁻¹
across these two bins. In the coarea expression p(s)=∫ρ(q)/|∇q s| dΣ, a small
local gradient compresses configurations and increases density; it cannot
alone explain away the depleted activated bin. This q-space gradient is a
geometric diagnostic, not the full Cartesian mass metric or a quantitative
separation of chemical and entropic free energies. The gradient components and
per-frame values are retained in results.json/frames.npz.

Support is finite, yet not a convergence certificate. The 0.3125 bin has weight
ESS 142.6 and 11,172 frames, but one history supplies 70.79% of its weight
(1.90 effective histories). At 0.3375, 29.7%/40.4% of conditional activation/delivery
mass is in 0.1 Å cells with ESS < 10. In the conditional physical two-dimensional grids at s=0.3125, 35.6% of
(q_acyl,q_act) mass and 61.8% of (q_acyl,q_del) mass lie in 0.1×0.1 Å²
cells with ESS < 10. The dominant activation_support_3_11 history has zero HG1
owner changes across its retained early and late halves: both remain N-terminal.
Raw median q_del shifts −3.262 → −3.053 Å, while raw bin occupancy changes
66.4% → 71.6%. These chronology summaries do not refit MBAR or establish
convergence. Exact native chronology is retained;
weight ESS does not measure temporal independence or establish opposite-start
mixing. Existing branch hysteresis therefore remains relevant. Do not interpret
the 1D jump as a certified reaction barrier or use the displayed state populations
as measured thermodynamic populations.

## Concrete endpoint qualification proposal

1. Define full E–S and delivered-acyl ensembles using explicit chemical/proton
   inventories under the same Hamiltonian. Keep operational contact thresholds
   and threshold sensitivity visible; they are not bond orders or affinity assays.
2. Assess reference-path coverage of these ensembles in the physical charts
   (q_acyl,q_act) and (q_acyl,q_del), including transverse distances and unsupported
   cells. Inspect where the physical modes lie before any final normalization.
3. Parameterize or extend reference coverage into the full endpoint ensembles,
   freeze that construction using geometry/coverage criteria, and validate held-out
   states and time blocks. Apply the same justified construction to both channels.
   This proposal does not select endpoints or λ to lower a barrier or create a minimum.
4. Separately qualify joint sampling of activation and delivery if opposite-start
   proton/geometry hysteresis persists. Preserve every HG1/H1/H2 state and all
   current runs. A coordinate correction cannot create missing equilibrium mixing.

No frames were removed, energies smoothed, weights refitted, MD/NEB launched,
or production protocol changed. The figure bands show weighted 10–90%
population ranges, not confidence intervals. Matching bootstrap PMF uncertainty
belongs to the separate ongoing 200-refit calculation.

## Verification and provenance

- Original extraction verified all native source hashes and exact q parity.
- Analytic BGP gradient agrees with finite differences on 301 distributed
  configurations: maximum error 5.61×10⁻⁹ Å⁻¹.
- Finalizer exit 0; separate scientific acceptance explicitly leaves sampling
  convergence false. Ruff lint/format passed. Execution coverage: 98.54% of
  current analysis/plot statements; this is execution coverage, not unit-test coverage.
- First report attempt failed on empty outer display bins (-0.25..1.25); its
  script and job remain intact. Finalizer uses explicit 0..1 bins, the unchanged
  0.0125 reference, and direct local weight sums to avoid tiny-tail histogram
  cancellation. Native extraction cache was rechecked against all original hashes.
- Authoritative artifacts: results.json, native_source_hashes.json, frames.npz,
  conditional_support.npz/JSON, conditional_physical2d_support.npz,
  time_and_physical2d_support.json, acceptance.json; PNG/PDF figure and source retained.
