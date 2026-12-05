# Nyl12 execution plan from December 2026

**5 December redesign decision (EST).** Use qualified, distinct snapshots
from the relay PMF maximum bin as the primary templates for new design
batches. Retain shoulder-template data for historical comparison, and finish
the source-pinned shoulder-enriched batch already in progress. Record the
PMF version, bin bounds, source histories and snapshot identities at template
selection. Maximum-bin snapshots remain provisional transition-region models.

Aim for a 1:1 model count between the central L4 → L2 + L2 register
(2/2) and the terminal L4 → L3 + L1 register (3/1). Keep PA6
predictions unguided and assign each site's register after matched Amber
relaxation from its selected positive-phi Tier A/B amide. Count each
sequence–seed model once in a pure-register group when its qualifying sites
agree. Report mixed-register and unassigned models separately. Retain the
ordered acyl/leaving fragment sizes and all four site assignments. Use the
observed counts to direct additional predictions toward the less represented
register. Keep the same quality gates and retain surplus qualifying models.
Track the target of at least 25 unique two-seed AAAA sequences separately.

The next 48-sequence queue is `design/nyl12_maximum_only48_20261205`.
LigandMPNN uses maximum_bin_primary_01, with 16 draws for each qualified
mask and deduplication against 408 prior sequences. The other two
maximum-bin structures have earlier native forward evidence. Their
current protection profiles need separate qualification. Violet generation
waits for the current prediction workers to release the GPUs. The new
Azalea Amber stage waits for the ongoing shoulder-cohort Amber controller.
The completed continuation48 pilot recovered 0 2/2 and 8 3/1 at its primary
maximum parent, versus 12 of each at the later shoulder. These are
post-Amber sequence–seed model counts. All remaining models were unassigned
in this cohort. The later-shoulder sequence `continued_018` was 2/2 and AAAA
in both seeds. Use this baseline to evaluate the new 1:1 target.

**5 December checkpoint (EST).** Verbena is offline; retain its relay and
deacylation series for later reconciliation without guessing completion.
The most recent published relay fit remains the 208-history result. Its
raw closure and the 4 December continuation outputs are on Verbena. Violet
hosts fresh independent replicas in `relay_early_violet_20261205` and
`relay_late_violet_20261205` on physical cores 8–11. These retain the prior
early s≈0.30 and late s≈0.76 centers, unchanged Hamiltonian and distinct
thermostat seeds. Startup canaries passed and the four bias ramps are active.
Target canaries precede 15 ps of production.
When the older host returns, keep exact history identities in the fit and
include shared ancestors only once.

All 63 original direct windows have native and augmentation acceptance at
100 ps. The original analysis watcher timed out at the 85 ps publication.
The unchanged native export and conditional 200-refit analysis are running
in `direct_grid100_refit_20261205`; the new output root is
`analysis/direct_dec05_grid100`. The original-grid point peaks at 52.001
kcal/mol in the same s=0.4125 bin as the 85 ps fit, with 16 saved frames
and weight ESS 11.38 there. Conditional uncertainty is pending. The four
targeted 15 ps histories
completed on Azalea. A separate combined analysis uses the same once-only
5 ps discard in `direct67_dec05_refit02` and verifies all native and
cross-state biases before comparing
mode-specific geometric and weighted support near s≈0.4. The resulting
67-state point estimate peaks at 51.446 kcal/mol, with 270 frames and weight
ESS 42.70 at s=0.4125. The adjacent s=0.3875 and s=0.4375 bins have weight
ESS 2.77 and 4.13 and highest-frame fractions 59.7% and 46.8%. Target the
two distinct measured configurations from window027 frame54 of block03 and
window037 frame23 of block02. The stage-ready original mode1 extension is
held because it targets the central bin already improved by the four new
histories. Keep the original 100 ps and augmented fits independently
labelled while their separate conditional intervals finish.

The previous 48-sequence campaign yielded 12 single-model AAAAs from 96
qualified Amber relaxations and one paired AAAA, `continued_018`.
Twelve unique paired sequences now count toward the target of at least 25.
The already launched 48-sequence campaign uses 36 shoulder-parent and 12 maximum-bin
draws across the same three protection profiles at T=0.1. This prospectively
enriches the source of the previous paired success while retaining maximum
controls. All 48 new sequences passed deduplication against the prior 360.
The chain from local MSAs to both matched prediction seeds and an Amber
preparation gate is queued under `design/nyl12_shoulder_enriched48_20261205`.
Violet local MSA is active; a dependent Azalea engine canary gates two
Amber/scoring lanes for all 96 predictions.
Only accepted two-seed post-Amber AAAA geometries enter the target count.

**4 December recovery checkpoint (EST).** Both Verbena relay pairs are
running again in `relay_activation_paths02_20261204` and
`relay_late_paths02_20261204`, cores 4–7. Four completed blocks were
revalidated and adopted. The first recovery pointed the derived trajectory
analysis at the original history roots. The new release binds the actual
recovery roots and retains the previous native method and biases. Refit only
after accepted common prefixes and support checks. Direct US remains active
on Violet and Azalea.

The 92-QM WAT23283 retry (`qm_water92_preparation03`) used the same
DFTB3/MM model, all-steepest-descent minimization and a smaller initial step.
It finished at cycle 217 with RMS force 0.0991 kcal mol⁻¹ Å⁻¹ and zero
recovered SCC trials. Water O–C (3.230 Å) and attack angle (115.63°) retained
the near-attack geometry. Water H···Nα increased from 2.491 to 2.678 Å and
missed the 2.50 Å criterion. The gated coordinate-drive worker therefore
stopped before launch. Do not use the rejected restart as a reaction seed.

**3 December follow-through (EST).** Continue the deacylation search and
production redesign in parallel with the active acylation US campaigns.

- Screen distinct accepted acylenzyme pocket conformations for the joint
  attack and base geometry. Constructed water poses enter local
  accommodation checks separately from spontaneously observed hydration.
  Candidate acceptance requires the same neutral water and acyl connectivity
  after release of approach restraints in the established 12 Å movable
  region. If unsuccessful, diversify conformation and water histories.
  Verbena session `deacyl_diverse_pockets01_20261203` screens five base
  atoms in each of eight selected pockets from 20 accepted endpoints. It
  runs eligible limited native preparations and restraint-free checks.
  `deacyl_candidate_handoff01_20261203` records the exact mapping, hashes
  and native gate when one succeeds. The first 40 geometric screens
  yielded five constructed candidates. If none survives restraint release,
  `deacyl_hydration_contingency_gate01` conditionally starts two independent
  5 ps unrestrained continuations from the accepted 56 ps checkpoints.
  The first accepted restraint-free pose is `native01_pocket05_base13905`
  on Verbena. WAT23283 retained O–C 3.272 Å and attack angle 115.64°,
  with H···Nα 2.491 Å and donor angle 155.49° after 50 restraint-free
  minimization cycles. Acyl connectivity, SCC and the frozen exterior
  passed. This qualifies retention for the QM expansion audit.
  Separate force convergence and expanded-QM chemistry checks remain.
- After unrestrained retention, audit and promote the whole water. The
  product-removed model changes from 89 to 92 real QM atoms with seven
  unchanged link cuts, charge −2 and ten additional QM electrons. Preserve
  the native solvent and counterion inventory. Require a native finite-force
  and SCC probe before unrestrained expanded-QM reoptimization. The audited
  WAT23283 release was used with neutral water O/H/H as child atoms
  85394–85396 and the same topology, movable atoms and frozen exterior.
  The first zero-cycle probe passed the electronic checks but returned an
  empty force file. In `deacyl_water92QM_prep02_20261203`, the zero-step
  energy/SCC probe and separate one-step force-output canary passed.
  The unrestrained optimizer starts from the original accepted release,
  with a 1,000-cycle cap. Retain the
  specific base and mobile proton in the QM subsystem. Do not splice energies
  across the MM-water and QM-water models.
- On surviving optimization, drive water O–acyl C formation, water-to-base
  proton transfer and Thr OG1–acyl C cleavage with separately monitored
  coordinates. Audit Thr OG1 reprotonation and product proton balance before
  endpoint release. Use restrained driving only to generate candidate US
  starts. Require connected chemistry and forward/reverse checks before an
  umbrella campaign.
- Proceed with modeling the 48 sequence-accepted designs. Run their local
  paired-MSA searches concurrently with the two matched WT predictions.
  The 48-design local search and automatic pairing checks run on Violet in
  `nyl12_continued48_localMSA01_20261203`. The two persistent model workers
  queue 96 provisional predictions with automatic native structural checks.
  The first native physical pass triggers the receipt binder and a single
  Amber preparation check. That check gates later engine execution and
  merged ranking. The binder was verified against the prior WT receipt.
  Preserve two independent prediction seeds, native stereochemistry and
  assembly checks, matched Amber relaxation, and positive-phi Tier A at all
  four sites. Count unique precursors passing both seeds toward the target
  of at least 25. Reuse the ranking after each batch to direct further design
  and modeling. Current qualified count is 11.

**3 December late checkpoint (EST).** Verbena and Azalea rebooted during
the targeted umbrella runs. The original direct continuation on Violet remains
active, with 80 ps accepted across all 63 windows. The following recovery
releases preserve prior accepted stages and use the original Hamiltonian and
biases.

- Verbena resumed the same-bias OG1/Nα early-relay pair near projected
  s = 0.30 and the late-relay pair near s = 0.76. The early runs have both
  startup canaries and one target canary accepted. The late runs retain 5 ps
  of accepted production each. Compare equal retained prefixes and proton
  populations before refitting. Judge whole-path convergence by joint support,
  overlap, weight concentration by frame and history, and time-block
  stability. Extend beyond 100 ps where independent histories overlap but
  uncertainty or drift persists. Resolve disconnected proton populations with
  targeted states before committing resources to uniform extensions.
- The Azalea direct recovery reuses 39 accepted preparation stages, including
  three target canaries. Resume the fourth history from its last accepted
  ramp. Compare the two sampled joint-coordinate modes underlying the
  projected s = 0.40 maximum and require all four target canaries before
  production. Refit isolated checkpoints before changing the canonical PMF.
- The Nα-directed neutral water missed the donor and attack-angle gates after
  restrained minimization. Four alternate Asp oxygen screens yielded one
  Asp272-directed candidate (O–C 3.40 Å, attack angle 120°, H···O 2.27 Å).
  Native restrained minimization preserved its Asp272 hydrogen bond
  (H···O 1.70 Å, 160.7°) and passed SCC and inventory checks. Water O–C
  increased to 3.56 Å, above the 3.50 Å preparation gate, and release was
  held. Screen distinct accepted acylenzyme pocket conformations before
  further minimization. Keep the 89-atom QM region and neutral MM water
  during preorganization.
- The local WT alignment recovers 6,952 shared homolog pairs after explicitly
  demoting 1,101 orphan pair keys to unpaired rows. Every effective sequence
  and deletion row is retained. The actual eight-chain/four-ligand predictor
  dataset preserved all 6,952 shared homolog pairs and the native dummy
  template features. Matched WT prediction quality remains the release gate
  for the 48 new designs. The ranking still has 11 paired-seed AAAA sequences.

**3 December evening priorities.** First resolve full relay sampling and
prepare a chemically defensible starting geometry for deacylation. Then
complete the full direct path. Preserve active direct windows and the targeted
two-mode tests during this prioritization.

- At relay BGP s = 0.2875 and 0.3125, the 208-history point rises from 4.132 to
  11.827 kcal/mol. The two bins contain 22,738 and 11,293 saved frames and their
  weight ESS values are 89.8 and 144.5. The separate 204-history bootstrap
  intervals at those bins have widths 0.40 and 0.48 kcal/mol. These intervals
  quantify precision conditional on sampled populations. Earlier chemically
  resolved analysis found a projection switch in the same region. Evaluate
  same-bias opposite starts, local joint-coordinate overlap and block stability.
  The first post-rise bin has history-weight ESS 2.02 and one history supplies
  68.5% of its mass. Replicate the existing (-1.75,+1.00) Å q_acyl/q_act
  bias from independent OG1- and Nalpha-proton starts without adding a q_del
  restraint. Both replicas challenge the same sampled population. Both
  native startup canaries passed on Verbena cores 6 and 7 in
  `activation_replication01_20261203`. Target canaries gate excluded
  equilibration and 15 ps of accepted production per replica. Evaluate
  support using equal production prefixes and time-block stability.
  The late s = 0.7625 bin has weight ESS 1.31 and remains the clearest
  concentration bottleneck. The two native late relay canaries have passed
  and both histories are in production on Verbena.
- The original direct run has accepted 80 ps per window. The newer four direct
  histories target the two measured high-weight geometries underlying s = 0.4.
  They use distinct initial proton contexts per center. Two of four target
  canaries have passed. The other two histories are still approaching their
  targets. Production awaits the four-history gate. Compare fully accepted
  blocks, owner transitions, overlap with adjacent windows and peak frame
  weight dominance in an isolated refit before accepting this peak.
- The design target is now approximately 25 distinct sequences with AAAA in
  both matched prediction seeds, with all prior protection and physical gates
  retained. There are 11 at the current pinned checkpoint. The latest batch
  produced 17 single-seed AAAA and zero paired AAAA among 96 sequences. A new
  48-sequence batch uses the same six qualified mask/parent strata and new
  random seeds with deduplication. The 48 sequences passed sequence, tie and
  protected-position acceptance. Production modeling awaits local MSA
  qualification. The installed Lightning local-MSA writer assigns separate
  complex IDs to the alpha and beta chains, whereas the native ColabFold
  control groups them under one complex ID. A bounded local WT search tests
  the pairing hypothesis before changing the inference workflow. A tmux
  postcheck validates shared homolog keys, coverage and orphan keys after
  native A3M-to-CSV parsing. Next compare matched local and server WT
  controls before using the local workflow for design predictions.

- Among the 4,000 accepted hydration frames, the best joint proxy is
  retained_seed02, attempt06 production_01 frame 1 (zero-based). Its water
  O–C is 4.646 Å and its attack angle is 86.69 degrees. The 3.10 Å
  proximity to the leaving-product amine has poor donor orientation and
  does not identify a catalytic base. The closest approach is removed_seed01,
  attempt06 production_01 frame 15, at 4.090 Å and 73.45 degrees.
  Both observed inputs and source trajectory receipts are under
  `analysis/deacylation_start_20261203`. At the closest frame, the
  clash-free cone does not reach the Thr233 N-terminal nitrogen. A
  separate product-removed configuration from removed_seed02, attempt05,
  supplied a constructed start (water O–C 3.10 Å, attack angle 120°,
  H···Nα 2.33 Å). Only the three atoms of a native neutral MM water
  were moved. The revised Verbena preparation (`mmwater_preparation02`)
  began native DFTB3/MM energy evaluation after correcting an input-card
  ordering error in the first attempt. Restrained minimization gates an
  unrestrained retention check. The existing 89-atom QM region, −2 QM
  charge and links remain in use. Evaluate the QM atom inventory, links
  and charge before changing the QM region.


**3 December checkpoint.** The four relay joint-tail histories completed 15 ps
per history. The accepted 208-history refit has 161,600 retained frames and a
connected overlap graph. The four new histories added 14 raw frames to the
s = 0.7625 bin. Its Kish weight ESS fell from 3.76 to 1.31, while the largest
frame share rose from 50.9% to 87.3%. The dominant frame is from
tail_validation_Nalpha at BGP s = 0.77374 and joint coordinates
(q_acyl,q_act,q_del) = (1.171,1.247,0.291) Å. The projected maximum remains
26.24 kcal/mol. The diagnostic point and ordered-overlap plots were recovered
from the unchanged native fit after a plot-only missing-metadata error.
The 204-history confidence band is separate.
Two new histories target this dominant neighborhood at (1.17,1.25,0.29) Å
with the original 75/100/100 coefficients, opposite native proton contexts
and independent seeds. Verbena session `relay_actualpeak2_gate02_20261203`
uses physical cores 4 and 5. Verify native canaries, target occupancy,
neighboring bins and both retained halves before evaluating new weighted
support. Production is gated and automatic pooling is disabled.

The direct continuation reached 75 ps across all 63 windows and continues
toward 100 ps. The current projected maximum is 51.79 kcal/mol with 15 saved
frames, all from the early half, and weight ESS 10.38. The missing conditional
interval at this peak reflects inadequate bootstrap support. The three new
actual-peak diagnostics each completed 15 ps. After one 5 ps discard, the
three histories supplied 24, 48, and 48 peak-bin frames, all with HG1 nearest
the leaving nitrogen. These counts establish successful population of the
targeted region. The completed conditional 66-history fit used all cross-bias energies and
passed exact topology and frozen-exterior checks. Its projected maximum is
52.93 kcal/mol, with 135 raw peak frames but weight ESS 3.07. The targeted
histories broadly agree on proton ownership while weights remain concentrated.
The original 75 ps publication retains its own confidence analysis. The
66-history point requires separate uncertainty and additional support before
promotion. The two principal peak contributors are original configurations
from windows 27 and 30 at q_act approximately −1.52 and −0.14 Å, respectively.
Four new Azalea histories are in preparation in
`direct_actualmodes11_20261203`: two measured target centers with two distinct
native starts each. Native target canaries gate any production. See
`analysis/sampling_checkpoint_20261203` for the two diagnostic fits and plots.

The four product-state hydration histories completed 50 ps each. All
4,000 frames have no near-attack water, water-to-base hydrogen bond or joint
candidate. Closest approaches were 4.09–4.62 Å in the continuation with
angles 73–83 degrees at the respective minima. All waters remain MM. Inspect
water access and local acylenzyme shape before choosing a new hydration
strategy or promoting a water to QM.

The 96-design continuation completed 192 accepted models and yielded 17
individual AAAA models, with zero paired AAAA sequences. The combined
312-design ranking has 11 paired AAAA and 31 designs passing at least three
A/B sites per seed. The next milestone is a 12-variant primary panel plus
reserves reviewed against WT, with both substrate registers represented
where supported. Use the registered selection protocol and the new private
inspection bundles under `analysis/design_review_20261203`. Review current
candidates before allocating another generation batch.


**Evening native checkpoint, 2 December 2026, approximately 18:00 EST
(23:00 UTC).** The earlier dated observations below are historical.

- Relay original 57 windows have completed 100 ps each. Four joint-tail
  histories are actively sampling their second 5 ps production blocks;
  their first 5 ps passed acceptance. Do not restart the completed main band
  uniformly or call the corrective histories stopped. The next common 10 ps
  checkpoint provides the first post-discard samples from these four histories.
- Direct still has only the 65 ps common analysis: 15 peak frames, all in the
  early half and none in the late half. Forty main workers continue toward
  100 ps, but this alone has not repaired peak support. Those 15 configurations
  originate from windows 27/28/30, not the earlier window26 diagnostic center.
  Their median (q_acyl,q_act,q_del) is approximately
  (−0.129,−0.671,1.089) Å; q_h median is 0.396 Å. The observed HG1 is nearest
  the leaving nitrogen. Sparse historical coordinates cannot reconstruct a full
  native peak snapshot; new starts retain qualified full native configurations.
- The previous abrupt coefficient-50 OG-origin canary has genuine unresolved
  SCC integration steps, despite an MD exit at 100 steps. Its production gate
  correctly stopped. HG1 left all three potential donor/acceptor atoms before
  the first failure, supporting a force-kick diagnosis, not a claimed collision.
  Preserve this negative result. The new `direct_actualpeak09_20261202` runs
  three native-context canaries on Azalea cores 2–4, targeting
  (q_acyl,q_h,q_act)=(−0.13,0.40,−0.67) Å. It retains the original Hamiltonian,
  first two coefficients 100/100, and third coefficient 25; qualified gradual
  center/stiffness preparation and 0.25 fs steps replace the abrupt switch at
  the previous 0.5 fs. Initial shared/shared/Nalpha proton assignments remain
  explicit. All native SCC/inventory gates precede the queued 15 ps production.
  It has a finite 36 h wall limit; failed and superseded attempts are preserved.
- Hydration: retained replicas have accepted 20 ps each and are finishing 25 ps;
  removed replicas have accepted 25 ps each. All 1,800 saved production frames
  fail the near-attack criterion. Closest distances are 4.15–4.65 Å with poor
  attack angles. New immutable attempt06 queues another 25 ps per replica on
  the same cores, after accepted parent completion, with unchanged chemistry
  and fresh thermostat streams. Candidate holds and native failures stop blind
  continuation. This is a bounded 50 ps comparison, not indefinite hydration.
- Redesign: the original 144-sequence batch completed all 288 new predictions
  plus two reused WT tasks. At 22:50 UTC, 252 Amber endpoints were accepted,
  four native predictions rejected and 34 cases remained downstream. The fixed
  216-design ranking has 183 complete pairs; eight sequences are AAAA in both
  seeds; the full registered aliases and matched metrics are tabulated in the
  SI and the evening redesign checkpoint. Seven select 3+1 and one selects 2+2.
  These are geometric candidates, not proven improvements.
- A new bounded 96-design continuation has generated 96 unique sequences,
  using the unchanged six strata, two parents, three qualified masks,
  temperature 0.1 and four-copy ties. The generation guard checks all prior
  available precursor identities. Official Boltz/server remains the qualified
  workflow; Lightning/local remains unqualified. This finite expansion yields
  312 ranking entries and up to 624 distinct mature-chain queries; about 315
  designs would have modeling evidence after completion. These scopes differ
  from the entire historical archive. Native cache reuse/backoff and bounded
  MSA concurrency remain mandatory; no further expansion is authorized by
  this continuation without reviewing the local-MSA qualification gate.



**Evening execution verification (23:03 UTC).** Three direct actual-peak
ramp engines are active in immutable attempt10, after adopting the accepted
attempt09 native canaries with exact input/RNG/raw-output hashes. Corrected
derived timing uses the actual 0.25 fs native grid: 20,000 steps per 5 ps,
100 saved frames per 5 ps, and once-only first-100-frame production discard.
The preceding export failure was a hard-coded 0.5 fs parser assumption, not
a native SCC failure; it is preserved separately. All final-target canaries
still gate production. Source controls and next gates are in
`analysis/evening_us_checkpoint_20261202/actual_peak10_handoff.json`.

The matching 204-history relay CI completed at 21:04 UTC and passed exact
point/pool binding and numerical parity. All 204 lineages, including the twelve
additions, enter the 200 block-bootstrap refits. The BGP maximum-bin conditional
95% interval is 25.8845–26.5665 kcal/mol; this does not cure weak late-bin ESS
or establish convergence. New and old intervals are close but not identical;
39/40 BGP interval bins changed. No older CI was substituted.

New96 generation is accepted; two official Boltz predictions are active;
separate 312-design ranking and canonical-inspection publishers run without
modifying the earlier 216-design reports. The new downstream controller waits
for old144 resource leases to drain, then automatically qualifies its canary
plan before full processing. All new redesign phases share the finite 4 December
22:53 UTC deadline. Existing Amber scientific rejection criteria remain intact.
See `design/nyl12_balanced_continuation96_20261202/HANDOFF.md`.

**Native checkpoint: 2 December 2026, approximately 09:45 EST (14:45 UTC).**
Retain existing direct US, hydration and redesign. Matched WT/design MD remains
explicitly deferred. Static counts below identify this observation, not live state.

- **Relay: new 204-history point is available.** All twelve new joint-coordinate
  histories finished 15 ps production; discard the first 5 ps once per history.
  The pooled fit has 160,800 retained frames. Its BGP projected maximum is
  26.2429 kcal/mol, but the weakest bin has weight ESS 3.76 and one frame still
  carries 50.87% of its weight. That frame comes from the NEW target1 sampling;
  this is not persistence of the same old frame. There are 1,563 raw frames in
  the bin, but their weights give ESS 3.76. Its joint features are approximately
  (0.973, 1.305, 0.379) Å, in a rare tail of target1 rather than its bulk.
  The added histories have not repaired that bottleneck. All 2,400 new retained frames have HG1 on the leaving N; paired
  mean q_del differences are at most 0.0072 Å and half shifts at most 0.0106 Å.
  This supports that basin, not reversible exchange or orthogonal convergence.
  Prepare four bounded histories at (0.975, 1.30, 0.375) Å with existing
  coefficients (75, 100, 100), opposite starts and independent streams; retain
  the qualified ramps, 5 ps excluded equilibration and 15 ps production.
  Discard the first 5 production ps once; assess at 10/15 ps before pooling.
  Matching 200-refit uncertainty is running; do not reuse the old
  192-history confidence interval. Inspect the new histories' proton coordinates,
  opposite starts and halves before deciding another sampling allocation.
  Current evidence: `analysis/us_proton_refresh_20261202/status.json` and
  `relay204/checkpoint_15ps/` beneath the same directory.
- **Direct: 65 ps at all 63 windows has a complete analysis packet.** The
  75,600 retained frames give a hard-polyline projected maximum of 51.3990
  kcal/mol. Only 15 frames support that peak (weight ESS 10.39). The peak's
  bootstrap support is 0.965, below the publication threshold, so its interval
  is unavailable. This is not a validated activation barrier. Direct uses hard
  progress and relay's displayed point uses BGP; do not claim a matched-coordinate
  numerical barrier comparison. Forty Violet engines continue toward 100 ps;
  the finite follower analyzes subsequent common 5 ps checkpoints automatically.
  Use `analysis/direct_auto_checkpoints_20261202/run01/latest_complete.json`.
- **Proton location is explicit; mixing is unresolved.** All six original and
  four added direct diagnostic histories finished 15 ps production, with 10 ps
  retained each. Evaluate all nine real QM N/O-bound hydrogens, preserving shared
  states. The four added midpoint histories have HG1 on Nalpha in every retained
  frame and zero target attainment within 0.3 Å. Opposite-start agreement here
  means collapse into the same basin, not reversible proton exchange. At q_act
  target −0.3 Å, the coefficient-10 restraint retains about 10.5 kcal/mol of
  bias energy; the target is algebraically compatible with the original two CVs.
  The authorized next bounded test changes only that coefficient to 50 for two
  opposite starts, contingent on native force/energy, SCC and inventory canaries.
  Keep these diagnostics separate from the global PMF. See
  `analysis/us_proton_refresh_20261202/report.md`.
- **Four matched product-state hydration replicas are in production on Verbena.**
  Attempt05 successfully adopted heating; 5 ps equilibration is excluded.
  At the matched first 5 ps, all four have zero near-attack waters. The closest
  water remains 4.66–4.78 Å from the acyl carbon with closest-frame attack angles
  61–77 degrees. Product removal has not yet produced catalytic hydration.
  The retained product occasionally donates a hydrogen bond to water; this is
  not evidence that it accepts the water proton as a general base. An endpoint
  attack-cone screen shows a small accessible region after product removal,
  with active acyl-chain/Thr/Asn atoms dominating the remaining steric obstruction.
  This geometric diagnostic is not a free energy calculation. Preserve the
  two retained and two removed 25 ps runs, exact charge/link audits, distinct
  stage seeds and four-core allocation. All waters remain MM. Evidence:
  `analysis/hydration_assessment_20261202/README.md` and `ATTACK_CONE.md`.
- **Design ranking has improved in paired seeds.** Of 216 designs in the fixed
  ranking universe, 109 pairs are complete, 100 pending and seven failed;
  21 have paired pose recovery, eleven have at least three A/B sites per seed,
  and four have at least three A sites per seed. Balanced012, balanced047 and
  balanced048 have AAAA in both seeds; tail28 has three/four A sites. The first
  uses the 2+2 register, the latter two the 3+1 register, all with approved
  positive phi. These are structural candidates, not activity predictions.
  Use the live, finite `analysis/paired_design_ranking_20261202/follower_release01/current/`
  report and common inspection directory. Audit actual prediction/Amber workers
  independently of the ranking follower; missing downstream capacity must not
  be mistaken for an active relaxation queue.

**Execution follow-up, 2 December 15:03 UTC (10:03 EST).** Two paired native
canaries for the new four-history relay joint-tail release are running on
Verbena (`relay_jointtail4_gate01_20261202`, cores 0–3). Four 15 ps histories
remain conditional on native qualification; they are not already production.
The four matching relay CI workers were moved to separate physical cores 4–7,
leaving hydration on 12–15. No scientific process was stopped for this change.
On Azalea, four native evaluations verified the k10→k50 proton-bias energy and
gradient differences at both starts; maximum gradient residual is below
2.7e−4 kcal mol−1 Å−1. Two native 100-step canaries are running on cores 2/3
in `direct_k50_audit_canary06_20261202`; the finite separate
`direct_k50_prod_gate06_20261202` waits for acceptance before 15 ps production.
Parser-failed earlier audit attempts are preserved and contribute no samples.
See `analysis/us_proton_refresh_20261202/k50_handoff.json`.

Redesign prediction continues on both Violet GPUs. The downstream bottleneck
was repeated validation of identical frozen inputs plus an entire-journal
verification for every pending-resource event. The separate source05 controller
now deduplicates input verification within each sweep, preserves fresh artifact
checks and hash-conflict failures, and batches routine audit records into a
synced append-only trace with a main-journal digest. Actual scientific launches
retain separate logging gates; logging failure aborts the sweep. Thirteen
focused tests and a copied-native-state no-dispatch qualification passed.
`nyl12_balanced144_downstream05_20261202` preserves the original science plan
and deadline. Only verified superseded controller processes were replaced;
independent prediction, preparation and Amber jobs were preserved. At this
observation, 236/290 prediction tasks and 102 Amber/endpoint stages were complete
in this downstream campaign. These task counts differ from paired-design counts.

Burgin et al. PETase is now cited as R69 in the manuscript; ATESA and the
committor-histogram reference are R70/R71. Retain current US/MBAR, use the new
coordinate/state diagnostics and hydration controls now, and prepare a bounded
unbiased committor qualification after support/basin checks. A full TPS/iLMax
rollout and transmission-coefficient estimates remain prospective. There is
no new software dependency or restarted production PMF campaign.

The dated blocks below preserve earlier checkpoints. Current native JSON and
handoff records above determine execution state.

**1 December evening review — current decision priorities.** The design audit
pins snapshot `20261202T031510996681Z` (22:15 EST): 53 published design models,
26 with at least three Tier A sites from 24 sequences; 16 models are AAAA.
Only tail28 (3/4 A sites across seeds) and balanced012 (4/4) meet the three-A
criterion in both seeds. WT has 4/3 A sites and four A/B sites in both seeds.
Both lead designs have weaker native ligand confidence/contact-union ipSAE2
than WT despite strong pose recovery; no activity improvement is established.
The complete readable audit and all site/interface/register values are in
`analysis/tier_a_review_20261201/report.md` and companion tables, also included
in both ordinary and `--designs-only` laptop pulls. The masks identify allowed
positions, not actual substitutions. Keep the bounded 144-design campaign and
its automatic relaxation/scoring running; do not promote isolated best seeds
or silently omit missing/failed companions.

The 192-history relay point and matching 200-refit conditional uncertainty are
published and hash-verified. Twelve additional joint histories on Verbena are
still sampling; common 10/15 ps analysis gates, then matching final uncertainty,
run automatically. The new release must be assessed for opposite-start/joint
support, concentrated weights and physical endpoint basins before claiming
convergence. A narrow conditional interval is not enough. Re-evaluate the
maximum/shoulder redesign ensemble after this fit rather than changing parents
solely to follow a small one-dimensional peak shift.

The direct continuation now has 60 ps accepted at all 63 windows, with 40
workers continuing toward 100 ps. The old analysis was fixed at 55 ps and its
watcher had expired. The separate finite `direct_auto_watch01_20261202` follower
now automatically analyzes 60/65/70/75/80/85/90/95/100 ps after all native gates.
The 60 ps point/ordered overlap/halves have completed on Azalea; 200 matching
5 ps-block bootstrap refits are running on two low-priority CPUs. Native export
retains all 69,300 eligible frames, with no censoring; all 375 qualified modules
match, and Violet/Azalea PMF and overlap parity passed 1e-7. The 60 ps projected
maximum is 51.3501 kcal/mol; its peak still has only 15 frames (ESS 10.39), so
uniform continuation has not replenished that population. Automatic publication
requires matching point/CI/halves hashes; the pull script uses the atomic
`analysis/direct_auto_checkpoints_20261202/run01/latest_complete.json` index.
See its `HANDOFF.md` and `first_fit_observation.json`. Old sources stay frozen.
Six opposite-start diagnostic histories remain separate from pooled direct
statistics pending their own support and native Amber-build equivalence gates;
MBAR cross-host numerical parity does not qualify Sander Hamiltonian identity.

Next design gate: complete paired-seed ranking, protection/maturation and
assembly assessment as the existing bounded campaign finishes. **PI update:
matched MD for WT and leads is deferred until more high-quality candidates are
available.** Do not submit or prepare matched design MD automatically from a
Tier A or Pareto result. Its future preparation needs matched protonation,
mutation-dependent charge/ions and existing RESP/GAFF2 parameters. Final
experimental panels still require expression, maturation and activity/product
checks. Design QM/MM PMFs are not mandatory before PI nomination.

Hydration is complete at 151 distinct ps with zero near-attack frames. Four
Verbena physical cores are currently outside the 12 relay-core allocation.
The next proposed water experiment is a matched retained-product versus
separately prepared post-release hydration comparison, not an indefinite
extension. Its topology/QM/link/charge gates and interpretation are defined
below; no new deacylation dynamics has been launched by this review.

Earlier dated blocks below retain historical evidence and are not live job
status. Use native JSON states linked from the latest workstream audit.

**Register/direction audit and direct opposite-start checks:** reuse the pinned
`redesigner-agent` carboxylate-rooted graph helpers, not atom-name heuristics.
The whole-L4 source graph identifies C55/C54/C52 as carboxyl-end amides 1/2/3,
with ordered acyl/leaving products 3+1, 2+2 and 1+3. Native predictor names can
differ (e.g. native C53 becomes inspection C55), so table namespaces remain explicit.
Store both nearest-carbonyl and positive-phi geometry-selected registers at all
four physical sites. Both 2+2 and 3+1 cleavage configurations are eligible;
there is no central-amide preference in filtering or ranking. Ordered fragments
distinguish acyl-side from leaving-side monomer production. Favorable binding
geometry does not demonstrate product formation. Positive signed projected phi
remains the approved flipped local pose; this sign alone does not specify a substrate terminus or register.
The inspection publication adds signed phi and oriented product/register fields,
plus all 48 amide/site rows; coordinate and preexisting metric values are unchanged.

The sharp direct 55 ps maximum at s = 0.4125 is plotted point 27, not native window 020.
Its ESS of 10.40 represents 15 frames but only 2.19 effective histories; the late half
has zero observations in that bin and only 191/200 bootstrap draws support it.
No valid pointwise interval is displayed there. Do not smooth away the peak or
assume that moderate frame ESS justifies waiting. The broad high region persists
under BGP reprojection, so it is not solely an exact corner-pileup artifact.

Six direct same-two-coordinate diagnostic histories (three native proton-start
configurations at each original window 026/027 center) passed all six native
100-step canaries and actual export/cache integration. They are running on
Azalea in tmux `direct_opposite03_20261201`. Coordinates of every
movable atom/proton are retained from native frames; only the frozen exterior
is restored to its original 64-bit reference. Output-only verbosity provides
per-step SCC evidence. The finite 48 h controller is now running 5 ps of
excluded equilibration, followed by 15 ps production with a once-only 5 ps
production discard. Initial native bias energies agree with exact seed
coordinates within 0.0000461 kcal/mol. A separate attempted MDOUT/NetCDF
all-frame energy comparison failed because its time/stage correspondence was
not established; that diagnostic is preserved and does not establish parity. Original two-CV
centers and quadratic coefficients of 100/100 are retained. Shared-proton states are labelled explicitly,
not counted as deep owner-basin transitions. These are independent diagnostics;
build/boundary identity proof is required before any pooling with the older
DIRECT PMF. Existing relay US, direct 100 ps queue and redesign work are unchanged.


**Automatic inspection publication, verified 1 December:**
`analysis/nyl12_design_inspection/current/models` contains biological-canonical
PDBs; the compact 22-column `model_metrics.csv` includes register, ordered
products and signed phi. Full/site tables, Tier A/AAAA views, sequence summaries,
WT controls and checksum manifests are separate. Snapshot
`20261201T225818987205Z` includes 43 design models and 2,064 all-amide/site rows.
The original 30 PDB hashes and preexisting d1/phi values are unchanged.
A single-model AAAA result is not a paired-seed result. Corrected immutable
`publisher_release05` runs in tmux `design_inspection_publish06_20261201`;
a real incremental cycle with one new design and two matched WT controls passed.
Earlier failed publisher attempts are preserved. Both 2+2 and 3+1 registers
are eligible; none is preferred by the new annotation. The production rsync
filter and every manifest checksum passed a local transfer; the remote SSH leg
could not be exercised from Violet. Use the pull script's `--designs-only` mode.
Quantitative confidence remains explicitly review-required where no calibrated
threshold exists. Models and novel sequences remain private; source code and
aggregate numeric checkpoints may be committed.


**Direct55ps analysis, 1 December:** common63-window production is55ps, with
63,000 retained observations after the once-only5ps exclusion. The conditional
hard-progress PMF maximum is51.309kcal/mol; this is not a validated mechanism-
specific activation barrier. Global weight ESS is9.73, peak-bin ESS10.40, and
several populated bins have ESS1.6–2.4. The overlap graph remains connected even
at min-bidirectional overlap0.01, but its spectral gap is0.000731. Tiny edges
between progress-sorted neighbors do not prove missing windows: other edges
bypass them. HG1 samples OG1, Nalpha and leaving-N populations; only5/63windows
show owner transitions. Prioritize explicit joint proton-coordinate/opposite-
start diagnostics near windows026/027 before choosing supplemental centers.
The isolated100ps continuation remains queued; more duration alone does not
establish adequate mixing. Matching fresh200-refit uncertainty and halves are
running after point/overlap publication. Current plots are in
`analysis/current55ps_20261201` under the direct campaign.


**1 December — exact process audit and common design inspection:** Azalea
PID2719553 is a single active final bootstrap refit, not Sander; the other
configured workers are idle. Earlier four-worker wording described configuration,
not active work. A bounded three-CPU warm-start sidecar preserves the exact192
pool,200 seeded5ps-block draws and numerical acceptance criteria, with original
cold job untouched. Every new refit is checkpointed independently.

The balanced144 canary has passed and the bulk prediction release is active;
actual independent official Boltz processes have distinct GPU UUIDs. Score and
relaxation acceptance remain separate from geometry success. Final biological-
canonical models are published under `analysis/nyl12_design_inspection/current`
with compact `model_metrics.csv`, full/site details, TierA andAAAA views, WT
controls and per-sequence support. A single AAAA model is not a paired-seed
result. Confidence remains explicitly uncalibrated/review-required where no
validated quantitative threshold exists; presence of scores is not a pass.

The direct-path native audit found63 windows:34 at60ps and29 at55ps. A new
common55ps fit uses the same once-only5ps exclusion; matching uncertainty and
progress-ordered overlap are derived from the actual accepted prefixes. An
isolated100ps continuation queues blocks13–20 after all old60ps blocks and
old workers drain. Native Hamiltonian/options are preserved and old directories
remain read-only. Do not call60ps the completed common horizon prematurely.


**1 December 21:10 UTC recovery audit:** the first targeted sampling gate had
stopped after successful native canaries because diagnostics looked for a
campaign-root receipt in the wrong directory. A versioned path adapter adopted
the existing trajectories; no dynamics were rerun. Native acceptance and the
actual204-bias export/cache/merge integration now pass, and all12 Verbena Sander
workers are verified running under release03/collection02. The next eligible
point needs10ps production per new history after7–9ps excluded preparation;
early12-way throughput is1.67–1.72ps/hour. The first usable point PMF is
provisionally2December03–09EST, including fit time; this is not a convergence
deadline. Native release03 and authoritative collection05 are running; the
actual12-source export and204-bias integration pass with no failed histories.

The independent192-history halves each contain79,200 observations and both
MBAR fits are connected. BGP maxima are26.0893/26.3609kcal/mol (difference0.2715);
this is temporal stability of the maximum, not proof of joint support or a
validated activation barrier. Exact192 uncertainty remains active on Azalea
with four CPU workers; it is not GPU enzyme design.

Balanced144 downstream02 stopped on an incompatible native scoring receipt.
A source03 continuation adopts all six accepted Amber endpoints and routes the
native scorer to the actual predictor receipt; its first repaired scoring job
passes. Automatic canary release remains in place. New relaxed balanced003 has
one TierA site and paired A/B counts2/4 and3/4; no new AAAA model is established.
Three new designs have been modeled in six seeds, bringing the indexed recent
inventory to78 designed precursors and162 distinct native files (includingWT
controls/rejected outputs), while144 fresh sequences have been generated.
Use `nyl12_balanced144_downstream03_20261201` for current followthrough.

Resource audit: DGX SSH works with the existing aster key, but onlyGPU4 is free;
its installed Boltz runtime differs from the qualified cohort. Verbena has two
idle A6000 GPUs but only the CPU Amber runtime; exact approved Boltz runtime
staging/qualification is a separate bounded task before redistribution. Do not
mutate the live Violet UUID partition or duplicate assigned cases. Marigold has
no model server running; Lavender's unverified host key is not bypassed. Exact
approved Boltz environment/interpreter/checkpoint/MSA staging is now running
under `verbena_official_stage02_20261201`, followed by two cached-WT GPU
qualification cases. This does not yet authorize moving live case ownership.


**1 December — evidence-directed late sampling and design expansion:** all192
relay histories are complete (158,400 retained observations). The new point
maximum is26.2429kcal/mol at s=0.6875; the matched200-refit uncertainty calculation
continues on Azalea. Opposite-start analysis of all18 recent late histories
finds HG1 on the leaving nitrogen in every retained frame, with no ownership
transitions. The remaining low ESS is associated with poorly populated joint
coordinates, not two retained proton-owner populations. In the two weak bins,
weight ESS is3.615/6.324 and maximum single-frame contributions50.88%/33.57%.
The dominant joint geometries are not visited frequently by the existing runs.
The independent chronological-half MBAR comparison runs in tmux
`relay192_halves_20261201`; do not interpret its pending result as agreement.

The PI authorized targeted sampling. A new bounded12-history three-coordinate
release is running its qualification gate on Verbena for centers (0.75,1.30,0.40), (0.95,1.20,0.40),
(1.10,1.10,0.40) Å in (q_acyl,q_act,q_del), two native source lineages and two
native proton starts. Prospectively approved Amber quadratic coefficients are75/100/100
kcal/mol/Å² without a1/2 prefactor, compared with25/50/25 previously. Stronger
joint umbrellas must pass actual native bias/export/collector parity before
production. The durable tmux `relay_target12_gate02_20261201` automatically advances from
canary to production and10/15ps collection after acceptance; production is
still gated in the13:31UTC observation. The physical DFTB3/MM Hamiltonian, charge, parameters and12Å shell
remain unchanged; every new bias enters the global cross-bias matrix. Each new
history targets15ps production with the same once-only5ps discard. Preserve the
completed192 pool and its matching uncertainty; do not attach old intervals to
a future204-history pool. See the native diagnosis and forthcoming launch record
under `analysis/late_support_diagnosis_20261201` in the relay campaign.

All144 unique sequences were generated and pass the protection/tie audits,
with no overlap against the indexed75 designs orWT. A missing receipt-directory
publication failure was repaired by adopting all six completed native generation
jobs; no sequences were resampled and the original failure remains on disk.
Official/server MSA preparation for the six-model canary is active.
The144-sequence design campaign is running in tmux
`nyl12_balanced144_resume02_20261201`, with followthrough in
`nyl12_balanced144_downstream02_20261201`. Three48-design waves balance masks
v227/v228/v237 across the two qualified original TS parents,24 draws per
mask/parent stratum, and use two matched prediction seeds. Native/Amber workflow
canaries precede full release; a correctly measured zero-A/B canary is a valid
negative workflow result, not an activity requirement. The fixed shared deadline
is4December13:23:07UTC (08:23EST). Use official Boltz with ColabFold-server MSAs;
Lightning/local remains unqualified. No RFD3 or new dependencies are introduced.
The indexed inventory verifies75 unique modeled design precursors plusWT across
six recent TS cohorts, with156 distinct native files; generated but unmodeled
sequences, repeated seeds/copies and rejected-model acceptance are separate.
This is not a complete inventory of all historical modeling projects.


**Sequence selection and resumed core314 campaign:** use the prespecified
[sequence-level selection protocol](NYL12_DESIGN_SELECTION_PROTOCOL.md), not
manual sorting of repeated site/stage rows. The repaired score-first gate
verified90 native models,90 Amber endpoints and540 alpha-pair records before
resuming the exact held dispatcher in tmux `core314_selected_canary02_20261130`.
Its refreshed predecessor and CUDA guards passed; the core canary activated at
2026-12-01 04:57:46 UTC, with the original nonrenewable20h native/24h overall
compute allocation. Native full02 MSA preparation began; native physicality and
end-to-end canary gates remain required before cohort release. No US changed.
See [the dated native checkpoint](../analysis/nyl12_design_metrics_20261130/redesign_resume_checkpoint_20261201.json).

For selection, freeze coherent inputs and explicit endpoint receipts; the
compiled master omitted some later-completed QC flags. Do not infer missing
flags from completion alone. Require paired seeds and evaluate all4 sites/all
valid amide registers with positive phi. Report successive Pareto fronts,
matched WT and missing/rejection reasons. Prefer a small diverse experimental
round; do not fill12–48 places with failed or unsupported models. The first
ranked cohort is the original48 designs; core314 is a separate pending cohort.
Maturation, expression and activity remain experimental gates. New native/Amber
campaigns retain automatic geometric ranking; only identically normalized,
qualified confidence evidence can join the cross-cohort Pareto comparison.


**30 November evening movie publication:** `vmd_progress/current/view_path.vmd`
now resolves to `verified_expanded178_representative120_20261130_evening`.
The 120 unchanged native snapshots represent the accepted 178-history,
155,200-observation pool. Actual DCD frame 0 is independently verified bound
E–S (OG1–C 3.166 Å, amide C–N 1.372 Å, OG1–HG1 0.942 Å); smooth BGP ordering
has zero backsteps. Independent-history geometric jumps remain explicit; this
is an illustrative ensemble montage, not kinetics. Full Tcl/style and actual
filtered-pull/checksum tests pass; native VMD rendering is unavailable on Violet.
The pull script includes the frozen-checkpoint receipt. US is unchanged.


**30 November evening audit:** the twelve
Azalea activation/late continuations completed their adopted jobs normally;
their absence is not evidence of failed dynamics. Six repaired late controls
on Azalea and twelve complementary/bridge histories on Verbena remain active.
Violet's forty direct-route US workers and two hydration workers are unchanged.
The expanded collector failed because it expected one coordinate hash while
cross-build validation recorded two explicit proton-state coordinate hashes.
Repair the collector in a new frozen release, retaining the accepted proof and
all numerical/evidence checks; do not rerun completed dynamics or weaken the
cross-build gate. The new point fit must include every eligible accepted prefix,
without duplication; new histories retain the same once-only 5 ps exclusion.
Matching uncertainty is computed for that exact pool, not borrowed from174.
Use [the native checkpoint](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/relay_us_checkpoint_20261130_evening/status.json)
and [handoff](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/relay_us_checkpoint_20261130_evening/HANDOFF.md)
for actual observation time, counts, fit state and current output paths. A
smooth plot alone does not establish convergence or an activation barrier.


**Late-ESS repair and expanded follow-up, 30 November:** six late histories
had normal excluded1ps dynamics but a wrong metadata-directory lookup stopped
the analysis/collector. Six repaired native workers resumed from that accepted
checkpoint; twelve healthy continuations are preserved and have a guarded
metadata-recovery watcher. A new12-history late-support arm is running
on Verbena (complementary N-terminal-HG1 starts and joint-coordinate bridges).
If all are accepted, the final expanded pool is192 histories/158,400 retained
observations. Keep the old180/156,000 target labeled as a subset. New collectors,
plots and matching uncertainty must use source-bound prefixes and no duplicate
discard. See the current update and the versioned repair/expanded handoffs.

**Current accepted canonical CI:** all200 exact draws for174/151,200 have
completed via validated numerical rescue; BGP maximum26.188 with conditional
95% interval25.872–26.548kcal/mol. The old199/200 worker status is process
history, not the accepted result. Low late ESS and physical endpoint basins
remain unresolved. `scripts/nyl12_status.sh` now displays both states explicitly.


**Final uncertainty is queued:** Azalea tmux `relay_final180_ci200_20261130`
waits for native drain and the exact180-history/156,000-observation final
checkpoint, then runs the original200 seeded5ps-block refits on four CPUs.
It uses a separate frozen analysis release and has48hqueue/36hcompute caps.
New pool point/logweight parity is required; no old error bars are reused.

**30 November afternoon release:** review the dated afternoon section of
[the current checkpoint](NYL12_UPDATE_20261130.md). Queue12 existing relay
histories15→30ps plus six late three-coordinate paired histories15ps, with
unchanged physical Hamiltonian and exact mixed-bias pooling. The next decision
is joint support/paired-start/temporal agreement, not visual smoothness or a
promised convergence date. Keep all existing US and design jobs intact.
Core314's malformed first native canary remains quarantined; a bounded new
full02/full03 canary continuation is being qualified. Tail11/28 now match WT8/8
minimized A/B site instances; complete RMSD/interface comparisons are pending.


**30 November execution release:** finish 51 accepted-native Amber/scoring
cases through the source-pinned release05 controller; original 39 endpoints
remain adopted. Eight new combined91 control sequences use both Violet GPUs.
The PI approved 16 new core14 sequences (314 mutable positions, M1 retained)
for a bounded comparison with those 237-position controls. Each cohort has two
matched prediction seeds and exact WT adoption. Core generation/prediction and
subsequent Amber/filter/ranking are persistent queued jobs, with a full actual
canary before cohort release. No MD is launched by this workflow; use the
[separate validated MD procedure](DESIGNS_MD_COMPARISON.md). Existing reaction-
state parents remain appropriate provisional design inputs under the latest
peak audit. Active CI/US remain unchanged; only the explicitly superseded
canonical waiter was stopped. See the current dated update and job register.

**30 November checkpoint supersedes earlier execution estimates:** the latest
canonical point fit contains 174 histories/151,200 observations; all 52
corrective histories reached 15 ps. The fixed BGP maximum is 26.1881 kcal/mol
at s=0.6875, still not an accepted activation free energy. Prioritize matching
uncertainty, chronological stability, physical endpoint basins and rare late
joint configurations. The completed overnight design pilot identifies tail_43
and tail_44 for possible matched MD, with no computational WT-improvement claim.
See [current evidence and next decisions](NYL12_UPDATE_20261130.md). All dated
execution tables below remain historical; no blanket sampling continuation
is implied by them.

**Paired activation ETA, 29 November 20:07 EST audit:** common 10 ps production
is estimated near **30 November 02:10 EST**, with a **01:30–03:25 EST**
throughput-scenario range plus fitting/validation. Automatic paired-start and
full-profile analyses are required; do not wait for late-delivery histories.
The first 5 ps is discarded once. Distinguish frozen controlled comparisons
from a canonical fit including all accepted data without duplicated prefixes.
The corrected collector and canonical publication follower are both running;
native prefix-replacement and real estimator-to-plot integration checks pass.
No additional PI request is needed to trigger the first fit or later matched
uncertainty analysis. Sampling convergence remains a separate scientific gate.

**Current activation correction:** [protocol and result](RELAY_ACTIVATION_RESOLUTION_20261129.md).
Physical-coordinate analysis gives a continuous, uphill conditional
proton-transfer profile where historical s switches populations. Its
+11.61 kcal/mol basin difference is not the overall barrier. Eight DGX
disk-guard failures now continue on Azalea with identical scientific inputs.
The recovered 52-history collector has passed a live dry cycle and runs in
tmux relay_joint_recovery52_20261129; its first paired-activation checkpoint
does not wait for late-delivery histories. Healthy scientific workers continue.

**Latest correction, 29 November evening:** the early progress coordinate
does not describe monotonic attack. The reference OG1–C distance retreats,
and off-reference unactivated states project forward as other distances change.
The weighted pool reproduces this effect. Before accepting a barrier, inspect
joint physical-coordinate support, reference distance and opposite-start mixing
in the already running three-coordinate controls; establish physical endpoint
basins. Do not force monotonicity or omit observations. Existing jobs continue.
The new representative movie must have verified bound geometry at actual
DCD frame 0; the prior startup-only frame-29 change was insufficient.

The bad opening frame satisfies the intended distant-tail bias: q_acyl target
−2.6 Å, q_act target −0.8 Å, both Amber rk2/rk3=25, with calculated total
penalty 2.175 kcal/mol. It is not a failed binding restraint. The abrupt
weighted proton-distance change near s=0.3 joins distinct conditional
populations; none of 2,279 consecutive native pairs crossing those bins
changed HG1 owner. Test proton-state overlap explicitly with the running
three-coordinate controls before treating this feature as a resolved mechanism.

Updated 29 November 2026. This is the compact operational plan; prior dated
roadmap entries remain historical evidence. Scientific conclusions and actual
job acceptance are separate.

## Current evidence and expected checkpoints

The sampling table is the **29 November 16:35 EST native audit**. The generated
JSON checkpoint supersedes static counts and execution stages after that time.

| Relay histories | Accepted production per history | Retained after the fixed 5 ps discard | State |
| --- | ---: | ---: | --- |
| Original 57 | 100 ps | 95 ps | Complete |
| Older supplements 65 | 30 ps | 25 ps | Complete |
| New two-coordinate controls 24 | 5 ps accepted; approximately 7.5–8.6 ps live | 0 ps accepted | Target 15 ps production |
| New three-coordinate histories 28 | 0 ps production | 0 ps | Excluded approach/equilibration; target 15 ps production |

The native older-122 pool now has **140,800 retained observations**, 80 ps more
than the 139,200-observation freeze in the running controlled comparison.
Do not alter that frozen baseline. Before final publication, perform a canonical
merge/refit using every accepted eligible source, including the newer 80 ps;
keep each controlled comparison and its exact source identity separately.

At measured native throughput, the 24 controls should reach common 10/15 ps
around **29 November 17:45/19:45 EST**. The full 174-history controlled
comparison should become eligible around **30 November 12:00–14:00 EST**
at 10 ps, and **18:00–20:00 EST** at 15 ps, followed by validation and fitting.
DGX histories currently set the common horizon. These estimates include
remaining excluded approach/equilibration and assume sustained rates. They
are not convergence deadlines. Completed checkpoints supersede these estimates.

The 15 ps pilot retains 10 ps per new history and supports the existing paired
5 ps-block uncertainty procedure. We are **not** targeting 100 ps for every
supplement. First assess where more observations or a different coordinate
are needed. A proposed next cap is 30 ps for specifically named unresolved
histories, with a new source-bound continuation plan; no automatic blanket
extension or changed-method retry is authorized by this document.

## Workstreams and finite budgets

| Priority | Workstream | Current execution | Next release gate |
| --- | --- | --- | --- |
| 1 | Relay PMF | Existing sampling and 52-history collector continue; common 10/15 ps analyses automatic | Native parity, critical-region support, opposite-start agreement, endpoint basin definition and time-block stability |
| 1 | Nyl12 redesign | Four masks qualified on two parents; 48 unique designs accepted; finite 98-model overnight pilot with WT controls running | Automatic native QC, Amber, ipSAE2, RMSD and all-four-site positive-phi comparison; stop new work 06:20 EST, GPU drain 07:20, final CPU report 07:30; preserve relay US |
| 2 | Direct comparator | 40 actual direct-US engines continue on Violet; fixed-protocol watcher active | Same statistics and physical reference basins; audit actual proton channels before calling the marginal a direct-only mechanism |
| 3 | Deacylation | Main hydration run completed; two finite 25 ps branches continue | A chemically defensible reactive-water/base model and validated expanded-QM setup before chemical path or US |

No current scientific jobs were stopped by this checkpoint. Do not infer a
pause from old narrative entries: the live audit found 40 direct-US engines
and two hydration engines on Violet. Verbena has 16 new relay histories,
Azalea 24 earlier plus four new relay histories, and DGX eight new relay CPU
histories with zero GPUs. When a finite cohort finishes, re-evaluate actual
free physical cores. Moving a running history requires a validated checkpoint
handoff that prevents double execution and preserves chronology; no such move
is represented as already automated here.

## Relay and direct PMF acceptance

All native process, SCC, thermal, frozen-exterior, source and bias-energy checks
must pass. Then require empirical support across the relevant physical
coordinates, not just a connected global MBAR graph. Examine effective support,
dominant-frame/history weights, proton configurations and opposite-start
distributions in early activation, the addition region, the maximum and late
delivery. Check cumulative and trajectory-half stability with uncertainty;
the existing confidence intervals remain conditional on the sampled ensembles.

The endpoint reference must span and represent physical E–S/product basins.
Do not force a well, omit inconvenient states, change bins to lower the barrier,
or equate smoothness with equilibration. Proposed operational precision targets
for review are approximately 1 kcal/mol stability of barrier/basin differences
over successive additional blocks and a comparable statistical error budget;
these are not universal proofs of convergence. Slow orthogonal motion or
starting-state disagreement takes precedence over a narrow interval.

Use exact native two-/three-coordinate bias functions in one global MBAR fit.
Preserve the fixed discard once per continuous history, physical Hamiltonian,
atom mapping, proton inventory, temperature and uncertainty procedure across
comparisons. Different bias coordinates do not themselves change the unbiased
Hamiltonian. A mixed proton-channel marginal must not be advertised as an
isolated direct-mechanism barrier. Additional direct sampling is conditional
on useful support, not an automatic attempt to rescue a high barrier.

## Redesign proceeds alongside PMF convergence

The current exploratory parents are the actual BGP-maximum-bin structure
(s=0.687415) and shoulders at s=0.420701 and 0.578820. These are input-qualified
reaction-state structures, not verified first-order saddles. Retain the 101
protected positions, including K156/L235 and the maturation tail, and identical
sequences in all four copies. RFD3 remains outside the critical path.

The new 3×8 pilot produced **24 raw/24 unique sequences** with protection/tie
checks passed. The finite cross-score follower completed using those sequences
and generated no additional sequences. Scores across three reaction states and
the existing E–S context are sequence/structure compatibility diagnostics,
not activation energies or activity predictions.

All canonical substitutions are retained locally in
`design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/analysis_summary_20261129/candidate_summary.csv`.
Candidate names are scoped to this campaign; similarly named older sequences
must not be substituted.

The proposed modeling controls are relay20261129_22 (best overall cross-score,
101 substitutions) and relay20261129_04 (best sequence generated from the
actual maximum-bin parent, 104 substitutions). They differ at 68 of 328
canonical positions. This is a deliberately diverse structural qualification
pair, not a prediction of improved activity or an experimental nomination.

Current budget: **two designs plus WT × two matched seeds = six models** using
the qualified upstream Boltz/ColabFold-server workflow. The exact six-model
input/execution/native-QC package passed its tests and a real WT QC replay.
Automatic approval review initially held the external submission pending
explicit PI authorization for these new protein-sequence payloads and
https://api.colabfold.com. The PI subsequently approved the three submissions
and six predictions. The source-pinned tmux queue
nyl12_controls6_upstream_attempt02_20261129 started on Violet after a retained CLI-argument failure was corrected; fresh
WT MSA preparation completed and the first design is pending at the server. A running queue does not certify model QC.
The earlier hold is preserved as historical evidence. Complete sequences,
substitution tables and query payloads remain local rather than being included
in this public-Git checkpoint. The PI subsequently authorized automatic
Amber/ipSAE2 followthrough; all six minimizations and native scores are now
complete. Both WT and all designs pass chemical/assembly/force checks. Only
WT seed3001 has assigned positive-phi geometry (two Tier A sites); all four
design models have zero. Full diagnostics and inspection models are published.
No MD is authorized by this stage. The [scripted pipeline](DESIGN_PIPELINE.md)
preserves original receipts and publishes zero-pass diagnostics. Keep four unguided L4,
potentials, no_kernels, three recycles, 200 sampling steps and the currently
qualified step_scale=1.5, with exact native provenance. Lightning/local is not
yet a qualified replacement; its diagnostic does not block this default.
Require native chemistry/assembly QC before Amber relaxation, canonical atom
and residue mapping, ipSAE2 and positive-φ Tier A/B analysis over all four
sites and every candidate scissile amide. Do not impose one substrate register
or use PA6 pLDDT as an activity filter.

If structural results support promotion, allocate matched independent MD to
at most two designs plus WT, initially two replicas each with the established
100 ns comparison horizon. Audit mutation-dependent system charge, counterions,
substrate parameters and protonation before launch. Native-Thr similarity is
a diagnostic. Reserve expensive QM/MM comparisons for one or two finalists;
PMFs and verified PES saddles are not prerequisites for PI experimental
nomination. Purified WT plus a few candidates can test expression, maturation
and activity. Crude-lysate values, especially discordant K59E, are provisional
calibration evidence rather than precise kinetic ground truth.

## Deacylation: test product access before extending hydration

**Updated 1 December 2026.** All existing hydration branches have finished:
main 101 ps plus 25 new ps per fork = **151 distinct ps**, including 1 ps
heating and 150 ps at 300 K. Shared 26/41 ps prefixes are counted once.
All 31 accepted blocks are verified. No saved frame meets the joint
O_water–C_acyl <=3.5 Å / attack-angle 95–125° screen. The best original
water approach remains 3.9436 Å / 80.08°. Waters were MM throughout these
hydration runs, so they cannot demonstrate water attack or proton transfer.
See `analysis/deacylation_review_20261201/summary.json` and its evidence hashes.

The retained leaving fragment comprises 40 atoms (39 product-topology atoms
plus transferred HG1), formal composition C12H23N2O3−. Its newly formed NH2
head is neutral, but its terminal carboxylate makes the whole fragment −1.
All 40 atoms are movable; nine are in QM. Product freezing therefore does not
explain its residence. Steric obstruction of water and constraints from the
surrounding fixed 12 Å exterior remain hypotheses requiring structural tests.
Carrier RESP partial-charge sums are not formal QM-fragment charges.

The 101-real-QM-atom seed adds one intact neutral water to the original 98,
retains eight link atoms, QM charge −2 and 378 electrons including links.
Its bounded 250-cycle DGX relaxation completed with SCC and acyl/proton
retention, but did **not** meet the stationary-point force tolerance. The water
moved to 5.1705 Å / 83.04°, so this is not a reaction-ready water minimum.
The full analytic force vector was not exported; no full-vector acceptance is
claimed. Force convergence for a stationary point is distinct from adequate
native force/SCC/chemical checks for an MD preparation.

The lead recommendation is a **paired product-state hydration test**: a
retained-product control and a separately equilibrated post-product-release
model, initially two short independent histories per state on the four free
Verbena physical cores after native preparation gates. This supersedes the
inventory audit's provisional intact-clearance-first preference. It tests the
practical consequence of product residence before investing in an uncertain
exit route through the fixed environment. Use current relay acylenzyme endpoint
conformations as additional seeds only after explicit bond/proton/state matching;
the original correlated hydration forks do not sample independent conformations.
The PI subsequently authorized and launched the four-history comparison;
consult the latest execution block and native continuation05 records above.

For the released-product model, remove the *entire* disconnected 40-atom
fragment and rebuild/equilibrate local solvent while retaining QM treatment of
the covalent acylenzyme. Recompute QM atoms/electrons/formal charge, links,
full-system charge and counterions. Do not infer the new QM charge by subtracting
the whole fragment's −1 because only nine fragment atoms were QM. Do not
protonate the NH2 head or add a proton without an explicit donor/microstate.
No unvalidated classical Thr-acyl force field is introduced for equilibration.
A hydration difference tests the product's combined steric/electrostatic effect,
not steric occlusion alone. Screen water attack orientation and contacts with
possible bases, not only the closest water–carbon distance.

If product release opens a credible water/base configuration, a subsequent
mild, staged, clash-checked **whole-fragment displacement** test can connect
product residence and clearance without deleting atoms. Preserve proton
inventory and acyl connectivity; stop if the route meets frozen solvent,
induces unintended chemistry or fails SCC. Release approach restraints and
check retention. Pulling work is not an equilibrium free-energy barrier.
Do not extend the existing unbiased seed indefinitely simply to wait for water.

The product-released branch measures chemistry conditional on departure.
Neither its absolute QM/MM energies nor its PMF zero may be concatenated with
the retained-product acylation PMF. A complete catalytic free-energy diagram
requires a defined thermodynamic connection, including release/preorganization
and concentration/reference-state terms where relevant. Deacylation may occur
before or after product release; the paired test does not establish ordering.

Use neutral Thr233 Nalpha as a primary water-base hypothesis and compare
Asp272/Asp274 or water relays only when joint native geometry supports them;
none is established for Nyl12. Require whole QM water(s), balanced proton
inventory, finite native forces, SCC acceptance and a qualified reaction bias
before chemistry. Monitor water addition, water-to-base proton transfer,
C_acyl–OG1 cleavage and eventual OG1 reprotonation. One water–carbon distance
alone is inadequate. A genuine local minimum or TI is not imposed as a gate
if the chemistry instead follows a concerted pathway.

Published precedents support treating these as distinct prepared states:
[Burgin et al., Communications Chemistry 7,65 (2024)](https://doi.org/10.1038/s42004-024-01154-x)
removed the first product and re-equilibrated before deacylation; this is
precedent, not evidence for Nyl12 product-release ordering.
[Human asparaginase III multiscale study (JCIM)](https://doi.org/10.1021/acs.jcim.3c00900)
examined the N-terminal Thr amino group as the water-activating base, providing
a testable family-level analogy rather than proof of the Nyl12 base.

## Deacylation resource and preparation decision — 29 November, 17:35 EST

The live audit found no defensible spare physical CPU capacity on Violet,
Azalea or Verbena. Geranium has 24 physical cores, load approximately 2 and
two other-user GPU processes; a bounded CPU-only task must recheck availability,
use distinct quiet physical cores, one thread per engine and low priority.
The DGX also has technical headroom. The PI subsequently explicitly preferred
bsd-a100 for new water work because another user is using Geranium. This
supersedes the initial Geranium choice: use one audited idle DGX physical core
outside the existing relay allocation (including its SMT siblings), with no
GPU requirement. Recheck resources and preserve all current relay/redesign
jobs. No further Geranium work is to be launched under this water pilot.

The two hydration forks still target 25 new ps each. Their latest native stages
had 5 ps accepted plus approximately 1.55 ps in the current unfinished block.
Measured-throughput completion estimates are 30 November 22:46–23:40 EST,
conditional on rates and acceptance/stopping gates. Unfinished blocks do not
enter accepted-frame totals or the negative attacking-water conclusion.

Coordinate driving is appropriate for **preorganization tests** before committing
to a chemical pathway. The closest carbonyl-side water is not automatically
the best mechanistic seed. At the 90.2 ps seed, its O is 6.94 Å from the neutral
N-terminal N, 7.59 Å from the nearest Asp272 oxygen and 9.86 Å from Asp274;
neither Asp has a covalent carboxyl proton in this native frame. The closest
water therefore supplies no demonstrated water/base proton relay.

A subsequent joint screen examined **448 accepted saved frames** (main 406;
21 distinct new frames per fork; stride five plus the campaign's closest
native frame). Only WAT23286 appeared within 6 Å of the acyl carbon in this
subset. None met the joint approach/attack/base-contact criterion. This is
a subset screen, not proof of no possible water/base network. Its scarcity
suggests inspecting access, amine-product occlusion and pocket reorganization,
rather than assuming that longer local hydration will solve the geometry.
Screen water approach, attack angle and water-H/base geometry jointly,
allowing alternative water identities and one-/two-water networks.

A sensible bounded sequence is: (i) screen existing hydration for joint
water/attack/base geometry; (ii) qualify one intact QM-water energy/full-force
evaluation on an idle bsd-a100 CPU; (iii) prepare at most four finite
water-positioning tests with excluded approach restraints, then release those
restraints and check retention; (iv) choose a base/proton relay from the
observed geometry before chemical coordinate driving. The initial screen and
native preflight do not authorize an assumed Asp-mediated chemical mechanism.
An approach test must maintain realistic water O-H geometry, the acylenzyme
and the existing 12 Å movable region. It must stop on SCC failure, steric
collapse or an unintended chemical change.

A chemical path should monitor water addition, proton transfer to the chosen
base, breaking C_acyl–OG1 and eventual proton delivery to OG1; a single
O_water–C_acyl distance is insufficient. Use the validated chemical path only
to initialize a newly qualified deacylation US/MBAR release. Include the
probability/cost of reaching its preorganized reactant state and use a common
expanded-QM Hamiltonian for reference and reaction calculations. Pulling a
water into position is not evidence that this population is favorable.

## Efficient review and handoff

Use the current JSON checkpoint and this plan as the entrypoint; the number of
files on disk does not require loading them into an LLM. Do not copy historical
logs or the entire chat into every task. Use a fresh, scoped task per milestone
with explicit parent/run IDs and checks; the journal and manifests retain the
cross-task history.

Suggested review prompt:

> Read the current checkpoint and active plan. Address only new failures or
> decisions for [workstream]. Preserve existing protocols and higher-priority
> jobs. Use scripts/lower-cost delegation for bounded checks. Stop at [gate]
> or [resource/time budget]. Report changed evidence, decision and next gate.

Use Standard speed and moderate reasoning for routine execution; reserve Ultra
reasoning for a difficult scientific decision or independent review. A newer
model is not automatically cheaper for an entire task. As checked on
29 November, official documentation lists GPT-6.2 Sol, with Enterprise
availability requiring administrator enablement, and the same published
Standard token credit rates as GPT-6.1 Sol. Actual credits depend on context,
reasoning, tools and caching. Check the institution's applicable rate card;
do not infer account entitlement or savings from public documentation.

References: [official model guidance](https://learn.chatgpt.com/docs/models?surface=app),
[pricing](https://learn.chatgpt.com/docs/pricing),
[context and AGENTS guidance](https://learn.chatgpt.com/guides/best-practices).

Consolidate the **index and selective handoff package**, keeping data in place:
code/tests/environment locks in Git; current plans and decision records in
operational docs; immutable raw runs on their recorded hosts; curated tables,
figures, movies and manuscript artifacts in publication/export manifests.
Include parameter releases, runtime/build identities, canonical atom maps,
proton inventories, parent restarts, failed attempts, acceptance receipts and
restart commands. Exclude credentials and caches. Hash manifest-listed small
artifacts first; hash large trajectories when transferring or freezing them.
Do not rebuild environments, move active trees or delete negative results to
make a handoff look tidy. Test the handoff by reproducing one accepted analysis
and restarting one small frozen-input calculation in an isolated location.

The current continuation JSON is already the deterministic observation/decision
index. A future registry extension should add missing host/parent/protocol and
prediction-QC contracts in a new qualified release; the current pinned plan
must remain immutable. The historical source inventory utility is a reusable
hash/allowlist pattern, not a complete multi-host registry.


Evidence for this update: [native resource/branch audit](../analysis/deacylation_next_steps_20261129/resource_audit/README.md),
[joint-water screen and chemical inventory](../analysis/deacylation_next_steps_20261129/chemistry_audit/README.md),
[workflow/handoff audit](../analysis/deacylation_next_steps_20261129/workflow_audit.md).
The subsequent explicit PI DGX host preference supersedes the initial
Geranium recommendation in the dated resource audit.


## Automatic delegation and MechanismAgent boundary — 29 November evening

The PI need not switch the chat-selected model for routine tasks. Follow the
explicit routing matrix in AGENTS.md: established deterministic scripts first,
Luna High for bounded extraction/reporting, Sol Low/Medium for scoped
implementation and plotting, and lead interpretation for chemistry,
statistical validity and design promotion. Sol High is reserved for a genuinely
difficult implementation problem. Give delegates small inputs and checks;
do not pass the historical conversation or duplicate reviews by default.
This routes child agents; it does not change the selected top-level model,
and no fixed credit-saving factor has been demonstrated.

The currently used MechanismAgent functionality is its existing notification
CLI. The QM/MM/US/MBAR, trajectory publication and LigandMPNN/Boltz execution
implementations remain the scripted, source-pinned Nyl12 workflows in this
repository. A MechanismAgent-branded email does not establish that a local LLM
planned or ran the scientific calculation. The DGX water baseline notification
at 17:55 EST was sent by the deterministic collector with zero LLM calls:
native exit0, SCC and chemical/proton retention passed, force convergence
false. It reports a completed bounded attempt, not a converged stationary point.

Use MechanismAgent's notifications and optional read-only evidence retrieval.
Do not migrate or duplicate working scientific implementations there during
the current deadline. A later supervised controller may invoke these exact
validated entrypoints through narrow, typed, budgeted adapters after explicit
release. Neither Nemotron/RAG planning nor autonomous chemistry/acceptance/job
submission is qualified by the current benchmark evidence. Publication,
convergence and variant-promotion decisions remain with the PI/lead.

The latest qualified point-refresh is being generated from 146 histories:
57 original at100ps,65 older supplements at30ps and24 controls at10ps, giving
143,200 retained observations after the fixed5ps discard. The28 three-coordinate
histories do not yet contribute. Each new control currently has only one
retained5ps block, so the established paired-block uncertainty procedure is
not eligible; no old uncertainty band may be attached to this new point fit.


### Current 146-history publication completed

The 18:00 EST source freeze has completed its native-parity and numerical
checks: 146 histories and 143,200 retained observations, with a connected
global MBAR graph. The fixed BGP profile maximum is 26.714 kcal/mol at
s=0.6875 relative to its fixed reference cell; this remains a projected
point estimate, not a validated activation barrier. The bin near 0.3875 has
weight ESS 2.07 and maximum single-frame contribution 69.4%; late bins
0.7625/0.7875/0.8125 have weight ESS 3.32/1.72/6.25. Peak-bin ESS 602 does not
resolve those limitations or hidden-state mixing.

The current movie contains 2,752 frames/19,967 atoms across all 146 histories.
Cached earlier snapshots remain explicitly labelled; 48 new control snapshots
come from eligible post-discard data. All frame-source mappings, coordinates,
CVs and monotonic BGP ordering pass, with zero backward steps. Immutable
publication hashes and the actual laptop pull rules pass; native VMD rendering
was unavailable for this refresh.

Entry points are scripts/refresh_nyl12_relay.sh and
scripts/refresh_nyl12_relay_movie.sh. The former **reproduces the declared
100/30/10 ps release** into a fresh output directory; it does not silently
choose newer horizons. The movie wrapper accepts the qualified source freeze
and explicit 10/15 ps export horizon. Both refuse accidental overwrite through
their underlying release logic. The separate automatic 146/15 ps CI hook is
not qualified; the existing automatic 174-history 10/15 ps controller continues.
Do not advertise either replay command as an unrestricted latest-data selector.

Curated readable PNG/PDF and measured-progress-ordered overlap plots are now
included in the existing laptop pull allowlist; raw weights/source caches and
internal job receipts remain excluded. The immutable current movie transfer
retains its existing checksum and resolved-pointer protections.

Evidence: [fit/replay scope](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest_refresh_20261129_1800/README.md),
[readable publication acceptance](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest_refresh_20261129_1800/publication_native146_readable/acceptance.json),
[notification provenance](../analysis/notification_trace_20261129_1800/README.md).


## Opening-movie correction and weighted binding audit — 29 November

The PI correctly identified a nonproductive opening pose. Native frame 0
matches every one of 19,967 exported atoms exactly: no atom-map or coordinate
corruption. Its OG1–C distance is 3.880 Å, oxyanion-hole N–O distances 6.259/7.744 Å,
attack angle 155.57° and phi −64.35°. It retains substantial protein contact,
so the direct observation is a flipped/displaced reactive amide, not a
demonstration of complete substrate dissociation.

Two presentation/validation errors are acknowledged. The former movie sorted
the hard extrapolated projection although it was described as BGP ordering;
it has 930 backward steps under true BGP. Its unweighted extreme opening also
was not checked as a representative bound E–S pose. Earlier statements above
that this movie had zero BGP backward steps are superseded by this correction.
The native MBAR data, weights and published BGP PMF did use the correct source
mapping and are unchanged by the visualization repair.

A complete selected-atom native audit measured all 9,326 first-BGP-cell frames,
covering 100% of its conditional MBAR weight. Positive phi accounts for 99.9735%;
both oxyanion distances are below 3.5 Å for 81.8556%, below 4 Å for 95.9616%,
and both exceed 4 Å for 0.1625%. Weighted means are OG1–C 3.111 Å,
Phe113 N–O 3.135 Å, Asn186 ND2–O 3.193 Å, attack angle 117.86° and phi +91.69°.
The original opening frame contributes 0.0001646% of the first-cell weight.
These descriptive, weighted results support a predominantly locally engaged
reactant region; they do not establish equilibration, a complete physical
binding basin, or a converged activation barrier.

The corrected immutable bundle is
vmd_progress/verified_relay_trueBGP_bound_initial_20261129/ under this campaign.
All 2,752 frames/19,967 atoms are retained with unchanged coordinate records
and true-BGP ordering (zero backward steps). The normal viewer opens at
sampled bound E–S example frame 29, pool row 130299; its OG1–C is 3.166 Å,
oxy distances 3.083/2.889 Å, attack angle 110.32° and phi +88.83°.
The all-samples viewer opens the same ensemble at frame 0. Both choices are
explicit in the viewer/README. This is a display choice, not a pose filter,
new restraint or modification of the PMF. Current/latest_verified point to
the correction; the previous bundle remains unchanged.

Evidence: [native/movie audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/movie_audit/diagnosis.json),
[complete weighted first-cell audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/pmf_audit/firstcell_geometry_weighted_complete.json),
[corrected publication](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/viewer_fix/publication_acceptance.json).


The stable movie CLI has been redirected away from the historical hard-order
exporter. It now reproduces only the hash-approved corrected release, requiring
a new absolute output directory and creating a separate fresh evidence
directory. Qualified source hashes are checked before execution, including the
unchanged v1 transformation and the isolated-I/O v2 wrapper. The repeatable
candidate replay never promotes itself. Its wrapper has 98% measured coverage;
11 focused regressions and the existing actual rsync checks pass. This does
not qualify automatic 15 ps/174-history movie publication or claim a native
VMD GUI render.
