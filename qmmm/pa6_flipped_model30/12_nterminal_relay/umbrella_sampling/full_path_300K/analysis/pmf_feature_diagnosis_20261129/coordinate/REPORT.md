# Frozen relay PMF: coordinate diagnosis, 29 November 2026

The small hard-projection maximum near s=0.55 is **not robust to the already fixed reporting coordinate**. The broad early feature survives that change but is **not established as a chemical intermediate**. More sampling alone cannot remove the deterministic singularities of the hard nearest-polyline coordinate. No primary PMF, trajectory, umbrella bias, Hamiltonian, proton inventory, reference path or global MBAR weight was changed.

## Evidence and uncertainty

All 122 histories and 135,200 accepted observations use the frozen `refresh_20261129/weights.npz` global probabilities. The original hard and BGP PMFs both reproduce to 7.11e−15 kcal/mol. All original input/source hashes remained unchanged.

The following contrasts subtract linearly interpolated fixed endpoint-bin free energies from the fixed central bin. They cancel every draw's additive zero. Intervals reuse the **existing 200 paired global MBAR refits**, resampling contiguous 5 ps blocks separately within each history. These are exploratory local contrasts conditional on this sampled pool, with no sampling-convergence or physical-metastability certification.

| Fixed contrast, kcal/mol | Hard polyline | Historical fixed BGP |
| --- | ---: | ---: |
| Early: F(.1125)−interp[F(.0375),F(.1625)] | 3.523 [3.432, 3.619] | 1.063 [0.960, 1.169] |
| Mid: F(.5375)−interp[F(.5125),F(.5875)] | +0.940 [0.810, 1.051] | −0.094 [−0.139, −0.044] |

Hard native-reference values at s=.5125/.5375/.5625/.5875 are 22.703/23.570/23.056/22.483 kcal/mol. Fixed BGP values at the same coordinate labels are 23.456/23.544/23.923/24.003. The BGP curve has no local maximum there. Equal numeric s values need not select equal physical configurations.

The **main comparison panel uses one identical E–S subset and mass**, not independent minimum shifts: F_C(s)=−kT ln[p_C(s)×0.025/P_ES]. P_ES=0.07326009921545826. The sampling expert's operational E–S definition requires HG1's closest donor among OG1/N_term/N_sub to be OG1, OG1–HG1<1.3 Å, the next donor >0.15 Å farther, C–OG1>1.8 Å and C–N_sub<1.8 Å. This is a geometric contact/proton definition, not a measured bond order. Its NPZ mask is frame-aligned and independently checked against every native CSV/CV observation. No bootstrap per-draw E–S mass was cached; the common-mask curves are point estimates. Original native-reference bands are plotted separately, unchanged.

## Why hard s produces persistent structure

The hard projection clips interior segment coordinates and assigns their nearest endpoint. Entire finite regions of three-dimensional q space can therefore collapse to exactly one node arclength. The resulting one-dimensional measure contains **point masses as well as continuous density**. At an exact-corner atom, mass divided by bin width depends systematically on the chosen width; it is not an ordinary smooth reaction-coordinate density. The corresponding local depletion, jumps and neighboring-bin contrasts cannot be repaired by accumulating more frames from the same distributions.

| Reference node (zero based) | s | Turn angle | Exactly clipped frames | Fraction of hard bin mass |
| --- | ---: | ---: | ---: | ---: |
| 6 | .156576 | 7.22° | 2,226 | 25.4% in bin .1625 |
| 8 | .293294 | 65.11° | 14,502 | 30.5% in bin .2875 |
| 20 | .537776 | 155.33° | 214 | 21.0% in bin .5375 |
| 21 | .587501 | 93.45° | 911 | 37.9% in bin .5875 |

The node19→20→21 detour is 0.89090 Å, compared with 0.22746 Å directly from node19 to node21: 3.92 times longer. Node20 overshoots in q_act and returns toward node21. The hard bin .5375 has weight ESS 112.4, a largest-frame fraction of 7.98%, and 54.75% of its probability from `main57/activation_full_031`. The analogous BGP bin has ESS 1695.7 and largest-frame fraction 1.30%, because the map partitions the same physical configurations differently; this is not independent new sampling.

The early region also lies far from the reference path. At hard s=.1125, weighted median transverse distance is .636 Å and 95.6% of bin mass has an alternative nonadjacent-segment distance margin below .02 Å. At s=.2625 median transverse distance is 1.807 Å. Weighted mean q=(q_acyl,q_act,q_del), in Å, changes from (−1.146,−.942,−1.209) at .1125 to (−2.163,−.884,−2.399) at .2625: apparent progress can accompany **increasing separation from acyl attack** while preserving the E–S proton/contact inventory.

These observations invalidate a mechanistic interpretation of the small 1D wiggles. They do not establish that every residual fluctuation is a numerical artifact, that the physical surface is flat, or that an important chemical free-energy rise has disappeared. The physical charts retain a substantial high-free-energy region. Its converged height and kinetic meaning remain unresolved.

## Fixed BGP is a diagnostic, not a replacement chosen for smoothness

The BGP definition and parameters were frozen on 26 November, before this diagnosis:

`s_BGP(q)=Σ_i u_i exp[−λ||q−Q_i||²]/Σ_i exp[−λ||q−Q_i||²]`, with `u_i=i/152`.

There are 153 uniformly spaced arclength quadrature nodes on the unchanged 39-reference polyline, unscaled Euclidean Å metric in the original ordered three CVs, and λ=2.3/(L/38)²=56.36835607868901 Å⁻² for L=7.675909222 Å. The 38-interval bandwidth rule is independent of the quadrature-node count. The old 40-bin [0,1] grid is reused. The original formula, tests, manifest and preregistered specification remain in `analysis/fixed_burnin_20261126/projection_sensitivity_20261126/`. Method reference: Branduardi, Gervasio and Parrinello, DOI **10.1063/1.2432340**; see the retained historical specification for the original citation.

Endpoint qualification prevents blind full-path promotion: hard s ranges from −.135934 to 1.093704, while raw BGP ranges from .0000150 to .9999044. Hard probability below zero is 5.6435%; above one it is 89.4553%. Thus **95.0989% of this global pool's probability lies beyond the hard path endpoints**, which bounded BGP compresses into [0,1]. Reference endpoint nodes themselves map to .007869 and .992131. Neither map has been recalibrated or extended here. Their native first-bin density zeros are different physical integrals.

PMF density depends on the coordinate measure and its Jacobian/coarea factor. There is no generally invertible one-dimensional transformation from hard s to BGP s: the same hard corner value maps to a distribution of BGP values. For example, exact node21 frames have BGP weighted p10/median/p90=.5253/.5450/.5670. Changing their histogram height cannot be called barrier improvement.

The fixed resolutions Δs=.0125/.025/.05 and shifts 0/Δs/2 are retained as point-only diagnostics. Their source curves, counts, masses, ESS and overflow are in JSON. No resolution was selected as the truth and no old confidence interval was transferred to a different grid. These are histogram integrals of the same unchanged probability measure, not interpolation or cosmetic line smoothing.

## Concrete reporting and correction protocol

1. **Keep the legacy hard PMF and fixed BGP as labelled coordinate diagnostics.** Do not use the small early or .55 features to nominate intermediates or report kinetic barriers. Preserve all signed numerical values and existing primary artifacts.
2. **Use two physical chemical charts as the primary mechanistic presentation:** (q_acyl,q_act) for activation/addition, and (q_acyl,q_del) for delivery. Use the same operational E–S contact/proton subset and explicit cell area, plus integrated chemical-state probabilities from the sampling audit. Both new 0.1 Å chart grids contain **all 135,200 frames, with zero frame or probability overflow**, and no −2 Å acyl cutoff. The full raw cell arrays are retained. Display gray for frame-weight ESS<20 and white for no observations; this threshold is a support flag, not acceptance or convergence. The earlier raw diagnostic zoom grid excludes 0.0001198 global probability; use the complete-coverage chart artifact for decisions.
3. **Correct sampling against physical deficits, then reuse the global cross-bias estimator.** In particular, test the separately reviewed direct (q_acyl,q_del) delivery-control pilot with paired source lineages, unchanged physical Hamiltonian, exact seed inventory, native energy/gradient parity and cross-bias MBAR validation. Extending a bias that does not control the missing coordinate is not an adequate corrective hypothesis. This coordinate analysis launches no MD.
4. **Require before quantitative acceptance:** native geometry/proton-retention checks; connected overlap for both physical charts; multiple independently seeded histories spanning the same proposed transition corridor; per-cell weight and lineage support; no dominant isolated frame; agreement of time halves, source lineages and increased block lengths within declared uncertainty; and reproducible integrated chemical-basin probabilities under contact-cutoff sensitivity. A 5 ps conditional bootstrap band alone cannot meet these requirements. Fixed-bin or global-maximum heights on this provisional surface are not validated rate barriers.
5. **Any later single continuous reporting coordinate is a separate prospective qualification.** Define regularization from reference geometry and basin coverage, extend both physical basins, test monotonic chemical ordering and endpoint measure, freeze parameters before new comparison data, and validate geometric/temporal committor relevance if kinetic interpretation is intended. Do not tune λ, discard nodes or launch another NEB to make this plot smooth.

## Artifact guide and checks

- `coordinate_geometry_diagnosis.png/.pdf`: early and mid zooms using one E–S reference; weighted support; raw physical diagnostic zooms.
- `native_reference_uncertainty.png/.pdf`: original full122 paired 200-refit bands and additive-invariant local contrasts.
- `physical_chemical_charts.png/.pdf`: recommended complete-coverage chemical charts and explicit ESS panels.
- `physical_chart_activation_addition.npz`, `physical_chart_proton_delivery.npz`: all unsmoothed cells, weights, counts, ESS and free energies.
- `results.json`, `support_by_bin.json`, `segment_transitions.json`, `exact_corner_mapping.json`, `physical_chart_acceptance.json`: authoritative numeric evidence.
- `fixed_grid_sensitivity.json/.png`: all six fixed grids for both maps; no transferred uncertainty.
- `job/` and `physical_charts_job/`: distinct successful detached tmux runs, scripts, timestamps, exit0, exact environment and input hashes. `source/`, `source_manifest.json` and `specification.json` preserve numerical source and intent.

Ruff passes. Six meaningful numerical tests pass with **100% geometry-helper coverage**. Combined tested and instrumented analysis coverage is **99% (169/171 statements)**; this includes execution against actual frozen scientific data and exact reproduction checks. Plotting wrappers are inspected visually; their display correctness is not inferred from coverage alone. No production dependency was added, no primary data were overwritten, and no scientific worker was stopped.
