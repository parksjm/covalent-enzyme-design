# Physical support of the sharp s≈0.30 change

Observed 29 November 2026, approximately 19:50 EST; source-bound diagnostic of
the accepted 18:00 pool, not live job status. All **143,200 observations / 146
histories and original common-fit weights** are preserved. No MBAR refit,
Hamiltonian change, sample rejection, smoothing, or new MD was performed.

The sharp BGP-bin population switch is **not an empty universal physical-CV
sampling hole**. In a declared intact-amide reactant domain, proton transfer
remains strongly uphill while the unsmoothed physical-coordinate density is
continuous through locally supported shared-proton observations. Projection
aliasing and a physical thermodynamic penalty coexist.

## Conditional thermodynamics: point estimates only

Domain D is −1.75 ≤ q_acyl < −1.25 Å, q_del < −1 Å and C–N_leave < 1.6 Å.
All **34,936 qualifying observations / 64 histories** contribute, with weight
ESS 1,486.73 and history-weight ESS 4.47. Native definitions are
q_acyl = r(C,N_leave) − r(C,OG1), q_act = r(OG1,HG1) − r(Nα,HG1), and
q_del = r(Nα,HG1) − r(N_leave,HG1), all in Å.

- Strict shared proton: |q_act| < 0.1 Å and max(OH,NαH) < 1.5 Å gives
  **1,596 observations / 13 histories; weight ESS 238.36; history-weight ESS
  4.84**. The leading history contributes 34.91% of this conditional mass.
- Unsmooth 0.05 Å q_act bins around zero have relative F = 11.81, 12.05,
  12.68 and 12.94 kcal/mol, each with weight ESS 78–106. The corresponding
  0.1 Å bins give 11.90 and 12.78 kcal/mol, ESS 167 and 152.
- Explicit OH < 1.3 Å / NαH > 1.5 Å and reverse basins give
  **ΔG(NαH − OH | D) = +11.61 kcal/mol**. Nearest-owner and q_act ±0.5 Å
  definitions give +11.57 and +11.65 kcal/mol. This is a conditional proton-state
  penalty, **not a global activation barrier or the profile's maximum**.

F = −kBT ln p(q_act | D), relative to each unsmoothed histogram minimum, at
300 K. Its measure is dq_act; the 2D maps use dq_acyl dq_act and marginalize
the explicitly selected q_del domain. No radial/Jacobian coordinate conversion
was imposed. These are fixed-estimator point estimates without CIs. Frame
weight ESS is not independent-time ESS; finite history support, orthogonal
state agreement and estimator uncertainty remain limitations.

## Joint support and projection

Across q_del < −1 Å, the unsmoothed 2D q_acyl/q_act grid connects OH and NαH
bands through four-neighbor cells with weight ESS ≥20 at 0.05, 0.1 and 0.2 Å
cell sizes. This is a marginal support diagnostic, not proof of full-dimensional
equilibration. In the narrower q_del interval [−2.5,−2.0) Å, the fixed-acyl
shared bridge retains 954 observations, ESS 120.58, and the 0.1 Å joint grid
still connects at cell ESS ≥20. Other q_del strata are much weaker.

The larger physical pre-delivery domain q_acyl < −0.8 Å, q_del < −1 Å,
intact C–N and strict shared distances has 1,910 shared observations / 17
histories, ESS 14.55. Its low aggregate ESS does not describe every local
physical strip. Within reference-node distance <0.5 Å, only ten shared
observations remain (ESS 4.48). Restricting reference distance moves the BGP
ownership crossover; changing scalar-bin width also moves its apparent edge.
The fixed reference's q_del changes are shown explicitly on the 2D map.

There are 153 adjacent nearest-owner changes with both frames in the declared
broad activation domain; their s range is 0.2101–0.29594. None is an s=0.30
mechanistic discontinuity. Persistent OH↔NH basin-to-basin episodes are zero
for the declared 1.2/1.25/1.3 Å bond and 0.1/0.2 ps dwell-span choices.
**Crossing both proton basins in every restrained window is not a requirement
for umbrella sampling**; these descriptive chronology counts do not certify or
invalidate restrained-ensemble overlap or mixing. Leave-group-out curves
condition the existing weights only and are not estimator refits or uncertainty
intervals. No physical reaction monotonicity was imposed.

## Deliverables and verification

- `conditional_activation_free_energy.png` / `.pdf`: standalone physical proton
  figure, explicit domain and basin ΔG, point estimates only; preferred main view.
- `physical_activation_joint_support.png` / `.pdf`: physical F, raw count and
  weight ESS with fixed reference colored by whether q_del satisfies the domain.
- `conditional_HG1_ownership.png` / `.pdf`: proton state versus BGP/reference
  distance and physical-domain/binwidth sensitivity.
- `diagnostic_conditioning_sensitivity.png` / `.pdf`: leave-group-out diagnostic
  and physical q_act density comparison.
- `results.json`: authoritative numerical summaries and per-history support;
  `joint_support.npz`, `transition_frame_pairs.npz`: grids and native pair indices.
- `final_manifest.json`, `scientific_acceptance.json`, source snapshots, tmux
  attempt folders and `coverage.txt` preserve provenance and limitations.

Eight focused pytest tests passed, including extreme 10³⁰ weight-range
accumulation, unsupported-bin behavior, physical holes, persistent versus
flickering states and time gaps. Ruff lint/format passed. Numerical-kernel unit
coverage is 99%; combined source execution coverage exceeds 99%. The full
project suite was not run for these isolated analysis/figure modules. All modules
are under 300 lines, no dependency was added, and all figures were inspected.

An initial weighted `numpy.histogram` 1D implementation suffered cumulative
subtraction cancellation and produced invalid small-mass fractions. Its outputs
are retained in `attempt01/evidence` and are **not accepted**. The corrected
`histogram1d` uses direct bin-index/bincount accumulation, passes a dynamic-range
regression test, and was rerun as `attempt02`. Direct masked support and 2D
bincount histograms were unaffected. Earlier assertion-tolerance/lint failures
and one rejected logger call are recorded in the append-only action journal.

Reproduce with the existing repository `.venv/bin/python` and the retained
`run_analysis02.sh`, with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1
and nice 19; then run `plot_activation.py`. The existing job launcher records
explicit commands, input hashes, environment, timing, logs and exit status.
Original frozen inputs, all failed attempts and unrelated jobs are untouched.
