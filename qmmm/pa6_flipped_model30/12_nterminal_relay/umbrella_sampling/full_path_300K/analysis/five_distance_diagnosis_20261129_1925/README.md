# Native five-distance and projection diagnosis

Observed 29 November 2026, approximately 19:25–20:00 EST. This is a fixed,
source-bound diagnostic of the accepted 18:00 pool, not a live execution view.

The unchanged MBAR weights cover **146 histories / 143,200 observations**:
original 57 at 100 ps, older 65 at 30 ps, newer 24 controls at 10 ps. The initial
5 ps is discarded once per continuous history, inherited from the accepted
cache; this analysis discards no further frames, changes no windows and refits
no estimator. Sampling convergence and a kinetic/barrier interpretation remain
unqualified.

## Main results

1. The OG1–scissile-carbonyl-C retreat is present in the weighted native data:
   mean 2.781 Å at s=0.025–0.050, increasing to 3.842 Å at s=0.275–0.300.
   It is not caused only by choosing unusual movie frames. The fixed structural
   reference itself bends back: 2.963 Å at s≈0.008 → 2.295 Å at s≈0.122 →
   2.767 Å at s≈0.294. This reference was assembled from driven/relaxed images;
   its ordering is not a kinetic trajectory or proof that this retreat is
   physiologically required.
2. The larger sampled retreat combines physically different histories with a
   scalar projection that assigns forward progress to distant, unactivated
   states. Mean distance to the fixed uniform reference nodes rises from
   0.733 Å to 2.156 Å across those bins. Within attack_tail_01_dominant_es,
   s<0.025 and s=0.175–0.300 frames have nearly identical mean OG1–C distances,
   3.6266 and 3.6405 Å, while q_del shifts −2.1014 → −2.4931 Å and HG1 remains
   on OG1 throughout. Thus the pooled curve is not a within-history
   approach–retreat chronology. No atom, sign or Å-scaling mismatch was found.
3. The sharp pooled change around s=0.300 is predominantly a conditional
   population switch: HG1-on-OG1 weighted fraction is 99.999121% in
   0.275–0.300; HG1-on-Nα fraction is 100% in 0.300–0.325. The dominant
   history changes from attack-tail families to activation_support_3_11
   (70.55% of the latter bin). Of 2,279 consecutive same-history 0.05 ps frame
   pairs crossing these two bins, **none changes HG1 owner**. They belong to
   the already Nα-protonated subpopulation, which has tiny weight in the
   preceding bin. Connecting conditional means does not show a discontinuity
   in a native MD trajectory. Projection and sampling limitations remain.
4. The original bad opening frame is a valid distant-tail source frame, not an
   attack-center frame: pool row 136899 is attack_tail_05_original_es,
   04_production_5ps, native frame 100, elapsed production 10 ps (absolute native
   time 15 ps). Its native centers are q_acyl=−2.6 Å, q_act=−0.8 Å, each with
   Amber rk2=rk3=25 kcal mol⁻¹ Å⁻². Actual C–N=1.369803 Å and OG1–C=3.879524 Å
   give q_acyl=−2.509721 Å; q_act=−1.080789 Å. The native harmonic formula,
   **25(q_acyl+2.6)² + 25(q_act+0.8)²**, gives **2.174818 kcal mol⁻¹**, exactly
   matching stored computed bias. Those centers favor OG1–C near C–N+2.6≈3.97 Å.
   The native restraint atom IDs match the intended mapping. Direct native
   bias parity is unavailable for this terminal frame: independent DUMPAVE
   ends at step 9990, while frame 100 is step 10000. The preceding 99 frames
   passed native parity: maximum error 0.007948 versus bound 0.012068 kcal/mol.
5. Preserve this estimator and current jobs. Use the existing three-coordinate
   controls, once accepted, to test joint physical coordinates, opposite-start
   agreement, proton populations, reference distance, time blocks and weight
   dominance. Define and support physical E–S/activated basins before interpreting
   ordered progress or basin free energies. Any revised path is a separately
   declared diagnostic; monotonic distance, deletion of inconvenient states and
   a visually smoother curve are not acceptance criteria.

## Coordinate definitions and source evidence

All three coordinates use equal, unscaled Å components:

- q_acyl = r(C_acyl,N_sub) − r(C_acyl,OG1)
- q_act = r(OG1,HG1) − r(Nα,HG1)
- q_del = r(Nα,HG1) − r(N_sub,HG1)

One-based native IDs: C_acyl 19916; N_sub 19929; OG1 13916; HG1 13917;
Nα 13905. `projection_diagnosis.json` retains exact native restraint lines,
hashes, early-bin sensitivity/reference-distance statistics and chronological
controls. `bad_frame_native_bias_and_switch.json` retains the exact bad-frame
source and parity limits. No new heavy-coordinate extraction was performed;
this diagnostic makes no new claim about retreat-region oxyanion/φ geometry.

## Deliverable allowlist

- `five_reactive_distances_weighted.png` / `.pdf`: standalone five-distance plot.
- `five_reactive_distances.png` / `.pdf`: weighted sample/reference comparison.
- `physical_coordinate_support.png` / `.pdf`: unsmoothed physical-coordinate
  histograms, relative F, raw counts and weight ESS. Red is the fixed reference;
  these are conditional sampled distributions, not a validated reaction barrier.
- `native_chronological_controls.png` / `.pdf`: six named histories in native
  time order, exposing projection variation at nearly stable OG1–C distance.
- `weighted_bins.json` / `.csv`, `reference.json`, `summary.json`,
  `projection_diagnosis.json`, `bad_frame_native_bias_and_switch.json`:
  authoritative numerical evidence; 10–90% ranges are observed spread, not CIs.
- `diagnose.py`, `quantify_projection.py`, `plot_five_distances.py`,
  `manifest.json`, `coverage.txt`, `verification.log`, `final_verification.log`:
  reproducibility, source hashes and checks. `attempt01.log` preserves the
  initial explicit source-path resolution failure.

Rerun the three scripts with the existing repository `.venv/bin/python`, from
repository root, in that order. Use OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=
MKL_NUM_THREADS=1 and nice19. No new dependency, GPU, MD launch or MBAR refit is
needed. Final checks: exact native coordinate identities within 10⁻⁶ Å, all
39 reference q vectors within 10⁻¹² Å, Ruff lint/format, exported PNG inspection,
and **98% execution coverage** of the three diagnostic scripts. Coverage is
script execution coverage, not a new unit-test suite; the full pytest suite was
not run for analysis-only plotting. Original cache, sources and jobs are intact.
