# Resolving the early relay free-energy feature

The sharp change near the historical path coordinate s≈0.3 is an unresolved
projection/sampling feature, not an accepted elementary-step barrier.
This decision supersedes using visual smoothness of that curve as evidence
for a physically resolved proton-transfer mechanism.

## Questions and physical coordinates

Separate three questions: does the reporter merge distinct chemical states;
are the relevant restrained ensembles connected and equilibrated; and what
is the thermodynamic cost of proton transfer once those conditions hold?
An uphill proton transfer is chemically possible and must not be removed
because it makes the profile less favorable.

Use the unchanged native coordinates, all in Å:

- q_acyl = r(C_acyl,N_leave) − r(C_acyl,OG1), describing addition/cleavage.
- q_act = r(OG1,HG1) − r(N_Thr,HG1), describing hydroxyl-to-N-terminal transfer.
- q_del = r(N_Thr,HG1) − r(N_leave,HG1), describing leaving-group delivery.

Verify absolute H–donor distances too: q_act≈0 does not establish a shared
proton if HG1 is far from both groups or already on the leaving nitrogen.
Track scissile C–N connectivity, substrate orientation and oxyanion contacts
as separate diagnostics, not as new post hoc filters on the PMF.

### What explicit proton resolution means in this campaign

DFTB3/MM already permits proton movement. Explicit resolution additionally
makes the two transfer coordinates separate umbrella variables, rather than
merely observing proton motion while biasing bond formation. The new three-CV
windows use W_i=25(q_acyl−a_i)²+50(q_act−b_i)²+25(q_del−c_i)² in kcal/mol
with coordinates in Å (Amber's convention has no extra factor of one half).
Centers are stored per window; paired original-OG1 and N-terminal-HG1 starting
structures experience identical biases. These windows are running but do not
enter a fit until their accepted production prefixes pass the fixed discard.

For each retained observation, the global estimator evaluates the actual bias
under every old two-CV and new three-CV umbrella. One MBAR normalization gives
common unbiased weights. Joint physical-coordinate densities and the full-path
report are calculated from those weights; the conditional +11.61 kcal/mol
result is never added to, spliced into or independently aligned with the full
profile. The historical scalar reporter remains diagnostic until it resolves
the supported chemical states and endpoint basins.

At the 29 November 20:07 EST native audit, all eight paired activation04–07
histories had completed excluded preparation and reached 0.50–3.85 ps live
production. The common 10 ps estimate was 30 November 02:10 EST, with a
throughput-scenario range 01:30–03:25 EST, followed by analysis. This is an
observed-rate forecast, not a convergence deadline. Verbena's activation05
pair was limiting. At 10 ps each contributes 5 ps after the once-only discard.

Automatic analysis compares paired proton populations and reactive-distance/
proton-coordinate distributions under identical biases, then regenerates full-path
profiles and joint maps. Common-prefix controlled comparisons are retained
separately from canonical most-extensive pooling, which must replace overlapping
history prefixes rather than append duplicates. Production qualification must
exercise the real estimator through unmocked plotting and final acceptance;
successful collection or mocked-plot unit tests are insufficient.

### Canonical full-path publication

The controlled 154-state checkpoint retains its originally frozen baseline
for attribution. It is not the most-extensive publication. A separate
source-bound canonical merge starts from the accepted 146-history freeze,
preserves all 122 older histories (including the later historical 80 ps),
and replaces the 24 overlapping 10 ps histories with their accepted 15 ps
prefixes. Actual native-data qualification verified exact equality of every
old coordinate prefix and matching bias, lineage, discard and source hashes.
Those replacements alone give 146 states/145,600 retained observations.
Adding the paired eight at 10 ps gives at least 154 states/146,400 observations;
other new histories enter only when their accepted prefixes become eligible.

The full-data first checkpoint is point-only if any selected history has only
one retained 5 ps block. A subsequent all-15 ps checkpoint uses the matching
200-refit paired-block intervals, never intervals from the older controlled
fit. Published PNG/PDF figures have actual New York publication dates and
source records containing exact global fit counts/horizons and hashes. All
publication remains marked as a sampling diagnostic until scientific gates
pass. Native sampling continues independently of the analysis processes.

## Analysis and sampling correction

1. Preserve the 146-history/143,200-observation accepted fit and the complete
   native pool. Its historical BGP profile remains a diagnostic. Do not smooth
   the jump, delete tails or change weights to obtain a desired barrier.
2. Examine joint F(q_acyl,q_act), with q_del and absolute H distances resolved
   separately. Declare any restricted chemical domain explicitly. A
   conditional surface is not the unrestricted acylation barrier; marginal
   surfaces cannot be joined by arbitrary vertical shifts.
3. Use the already prepared three-coordinate umbrellas to test the coupled
   proton states and opposite-start agreement. Keep their exact native biases
   in the global MBAR matrix. No new NEB, Hamiltonian, proton inventory,
   movable shell or temperature is introduced by this correction.
4. Recover failed infrastructure separately from chemistry. The eight DGX
   histories stopped at the 15 GiB disk-space reserve; accepted checkpoints
   remain valid. Continue them on audited Azalea cores with an explicit
   logical-history/source-location map and preserved excluded-stage chronology.
   Do not lower the storage guard or erase failed attempts.
5. Analyze the eight paired activation histories at their first accepted
   10 ps production checkpoint without waiting for the full late-delivery
   cohort. Preserve the common 5 ps production discard once per history.
   The first controlled fit also includes the 24 earlier controls and the
   exact frozen 122-history baseline; it is not an implicit latest-data merge.
   Full common 10/15 ps checkpoints and final canonical pooling remain distinct.

## Acceptance and finite follow-up

Native process/SCC, frozen-exterior, topology/proton inventory, chronology,
source hashes and exact bias checks must pass before a stage enters a fit.
Process success and a connected global MBAR graph alone are insufficient.

Inspect local window overlap, raw counts, frame/history weight dominance,
correlation times, separate starting families and trajectory blocks. Connected
support under several physical bin widths is useful evidence; an ESS cutoff
alone is not proof of convergence. Weight ESS is not automatically a number
of statistically independent configurations.

Strongly restrained individual windows need not undergo repeated complete
reactant-to-product transitions. Require connected restrained ensembles and
agreement in orthogonal configurations at identical targets. Opposite-start
agreement is a hysteresis test, not proof of global equilibrium. Shared seed
coordinates must not be represented as independent physical starting ensembles.

The first 10 ps checkpoint is point-only. At 15 ps, the existing paired-block
procedure becomes numerically eligible; its intervals remain conditional on
the sampled ensembles. Check block length against correlation/slow-state
behavior. Seek approximately 1 kcal/mol stability of relevant basin/free-energy
differences across added blocks and starting-family comparisons, with compatible
uncertainty. This is an operational precision target, not a universal theorem.

If proton-coordinate overlap fails, add only centers identified by measured
gaps or extend the responsible histories. If orthogonal geometry remains
initialization-dependent, first identify that variable before allocating more
identical sampling. Do not replace that decision with a blanket extension.
A final one-dimensional reporter requires evidence that it resolves the
supported pathway and physical endpoint basins. Otherwise report the supported
multidimensional surface and retain the unresolved barrier explicitly.

## Diagnostic result and execution checkpoint

In D: −1.75≤q_acyl<−1.25 Å, q_del<−1 Å and C–N<1.6 Å, all 34,936
qualifying observations contribute. The strict shared-proton subset has
1,596 observations/13 histories, weight ESS 238.36 and history-weight ESS 4.84;
one history supplies 34.91% of its mass. These are not 238 independent runs.
Unsmoothed 0.05/0.1 Å proton-coordinate bins yield compatible continuous
conditional profiles. Geometric-basin populations give
ΔG(N-terminal-HG1 minus OG1-HG1 | D)=+11.61 kcal/mol (point estimate).
This is neither the profile maximum nor the overall acylation barrier.
Local physical support and an uphill proton-state penalty coexist with
aliasing in the historical reporter. Orthogonal and starting-family sampling
still need corrective-data tests; no observation was removed from the global fit.

All eight DGX disk-guard failures now continue on Azalea from exact accepted
third excluded-stage checkpoints; eight native Sander processes at the fourth
excluded stage were verified. The 100-step canary passed SCC and frozen-outer
checks. The replacement 52-history collector passed a full live dry cycle
and runs in tmux relay_joint_recovery52_20261129, with a separate early
154-history activation checkpoint and subsequent full 174-history checkpoints.
Failed DGX attempts and the original failed controller remain intact.

## Electronic-structure context

The existing [embedded-method benchmark](qmmm_direct_pt_embedded_method_benchmark_20261110.md)
already examined OG1-to-N-terminal proton transfer on five enzyme geometries.
Its DFTB3-versus-ωB97X-D/def2-SVP relative-energy RMSE was 1.49 kcal/mol and
the endpoint double difference was −0.57 kcal/mol. The diagnostic DFT-corrected
PES remained uphill. The much larger DFTB3 error discussed for an earlier
gas-phase model must not be transferred to the embedded enzyme. These sparse
fixed-geometry checks are context, not a validated correction to the current
conditional free energy or evidence for complete QM-level convergence.

## Methodological basis

Rosta et al. demonstrated in a QM/MM enzyme calculation that a deficient
coordinate can bypass a proton-transfer barrier; extending the coordinate
changed the inferred mechanism and barrier ([R49](https://doi.org/10.1002/jcc.21312)).
This is a methodological analogy, not evidence for Nyl12 chemistry or nuclear
quantum tunneling. Zhu and Hummer provide adjacent-histogram consistency and
orthogonal-hysteresis diagnostics ([R66](https://doi.org/10.1002/jcc.21989)).
The present remedy retains MBAR; switching estimators does not supply missing
configurations or resolve an ambiguous reporter.

Evidence is retained under the relay campaign's
analysis/sharp03_resolution_20261129/ tree. Native run/acceptance receipts
supersede changing execution claims in prose.
