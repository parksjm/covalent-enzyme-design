# Nyl12: active plan through 30 November 2026

**30 November continuation:** the superseded idle canonical waiter was
stopped with explicit PI authorization; active CI/US workers were untouched.
The remaining 51 QC-passing predictions now have a finite Amber/scoring
continuation (`downstream/release05`), preserving the original 39 accepted
endpoints. End-to-end comparison/ranking and cutoff reporting are scripted.
Eight new combined-mask controls have been generated; their complete native/
Amber/scoring/ranking canary passed and released the remaining predictions.
The PI-approved 314-position arm is queued in tmux, retaining
M1/113/156/186/230–234/272–276, against the matched 237-position control.
It contains 16 new sequences versus eight controls, each with two prediction
seeds. Native resource-drain and scientific gates precede release. Protein-only
interface ipTM/ipSAE2 and contact maps accompany the WT comparison. The existing maximum parent remains in the latest peak bin; no
replacement is required for the exploratory pilot. Standalone MD validation is
[`compare_design_md.py`](../scripts/compare_design_md.py), documented in
[DESIGNS_MD_COMPARISON.md](DESIGNS_MD_COMPARISON.md); it does not launch MD.
The [30 November presentation](presentations/nyl12_progress_20261130/Nyl12_PA6_progress_20261130.pptx)
contains separate PMF, overlap and physical-window-position slides.

**30 November morning:** the overnight pilot ended at its finite cutoff with
91 native predictions (90 QC passes) and 39 accepted Amber models. WT has
4/4 positive-phi Tier A/B sites in both seeds; tail_43 and tail_44 each have
7/8 across two seeds, with lower native ipSAE2 and overlapping catalytic RMSDs.
These are dynamic follow-up candidates, not demonstrated activity improvements.
All 52 corrective relay histories reached 15 ps. The latest canonical fit uses
174 histories/151,200 retained observations, without duplicate prefixes; its
BGP diagnostic maximum is 26.1881 kcal/mol at s=0.6875. Physical reference
basins, late joint-coordinate support and matching uncertainty remain open.
The new movie has verified bound geometry at actual DCD frame 0. Read the
[30 November checkpoint](NYL12_UPDATE_20261130.md) first; dated material below
records earlier states. Native relay allocations completed normally, not by
interruption. Additional sampling needs a named, evidence-based continuation.

**Overnight pilot launched:** all eight native mask/parent qualifications passed,
and 48 unique designs passed profile-specific protections and four-copy ties.
The finite release contains WT + 48 designs × two fresh seeds (98-model ceiling),
with balanced arm/parent rounds. The two fresh WT native controls passed
physical/chemical QC (positive-phi A/B sites 3 and 0). Violet GPUs predict with
official upstream Boltz; Azalea GPUs provide qualified Blackwell Amber.
New prediction/preparation work stops by 30 November 06:20 EST; remote GPU
work is bounded through 07:20, CPU output drain/report through 07:30. The full
98 is a ceiling, not a completion promise. Relay US is untouched. See the
[overnight protocol and exact source/status paths](NYL12_TAIL_OVERNIGHT_20261129.md).
L235 remained Leu in all 24 L235-enabled designs; interpret this as sequence
recovery, not as an actual L235-mutant experiment.
Both fresh WT Amber endpoints converged and passed chemistry/assembly QC;
positive-phi Tier A/B is 4/4 after relaxation for each seed. The independent
ipSAE2 receipt handoff was corrected and a real native WT score completed;
valid Amber work was preserved.

**Latest PI scope:** publish the numerical design audit and manuscript/roadmap
updates. ColabFold-server MSAs are allowed for a few tens to a few hundred
sequences; larger campaigns must use qualified LightningBoltz/local searches.
WT-pose transfer is a quick optional diagnostic. Separate prospective masks
can release 221–229 and/or L235 while keeping 230–234 and the catalytic core;
historical 101-position designs stay unchanged. F226/W227 contact PA6 in all
three reaction-state parents and a productive E–S control; contact itself does
not establish harmful occlusion. The chronological contact audit and precursor
processing evidence qualify how that exploratory arm will be interpreted.

**Design-failure audit:** the correct ligand-aware checkpoint/context and
temperature 0.1 were used. All 24 designs retain the 101 protected positions;
227 positions were mutable, with 98–111 substitutions per design. Actual MSAs
remain deep, and protein confidence/scaffold agreement is comparable to WT.
The principal observed defect is substrate placement, rather than gross loss
of the catalytic protein geometry. Only two designed sequences have been
modeled; this does not establish experimental binding failure. Next prioritize
a small pose-controlled WT/design comparison and selective screening of the
existing pool over unbounded sequence expansion. The corrected protections
remain 113/156/186/221–235/272–276 plus interface/structural protections.
See the [quantitative diagnosis and scripted audits](NYL12_DESIGN_FAILURE_DIAGNOSIS_20261129.md).

**Automatic redesign pipeline:** accepted Boltz predictions proceed to matched
Amber relaxation, native ipSAE2 and complete four-site positive-phi analysis
through scripted, source-pinned stages. All six endpoints are force-converged
and chemically valid. WT seed3001 has two positive-phi Tier A sites; WT seed3002
and all four design models have none. Design04 seed3001 is the closest: all
four sites fail only the Asn186 contact. Full site/amide/confidence tables and
a checksum-verified, biological-numbered PyMOL bundle are complete. Native
confidence and relaxed geometry remain distinct; no MD promotion is justified
automatically. See the
[pipeline protocol](DESIGN_PIPELINE.md) and [live register](CURRENT_JOBS.md).

**Active correction:** follow the [early relay resolution protocol](RELAY_ACTIVATION_RESOLUTION_20261129.md).
Treat the sharp s≈0.3 change through joint physical-coordinate support and
opposite-start consistency; do not force a smooth or low one-dimensional
barrier. Eight DGX disk-blocked histories now continue on Azalea. The recovered
collector passed its first automatic 52-history iteration without failures;
a separate activation-first checkpoint precedes the full cohort checkpoint.
Existing accepted samples and healthy workers are preserved.

**29 November evening — movie and early-path correction:** the previous
viewer merely opened at frame 29; its actual frame 0 remained nonproductive.
The replacement selects native representatives and verifies bound E–S geometry
at actual frame 0, preserving the complete 2,752-snapshot archive. Separately,
weighted OG1–C increases from 2.78 to 3.84 Å across early progress bins while
HG1 remains on OG1. The reference itself retreats, and off-reference unreacted
structures project forward through changes in the other coordinates. This is
neither an atom-map error nor evidence for a required approach–retreat mechanism.
Keep sampling; evaluate the existing three-coordinate histories in physical
coordinates before accepting reaction ordering or a barrier. See the
[five-distance diagnosis](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/five_distance_diagnosis_20261129_1925/summary.json).

**Current plan and December continuation:** use
[NYL12_EXECUTION_PLAN.md](NYL12_EXECUTION_PLAN.md) and the deterministic
`./scripts/nyl12_status.sh` snapshot first. Original 57 relay windows are
100 ps each; all 65 older supplements now reach 30 ps. New corrective groups
target 15 ps production, not blanket 100 ps. The first full corrective
10/15 ps checkpoints are projected for 30 November noon–14:00 / 18:00–20:00
EST, plus analysis, with convergence still an open scientific question.
The older native pool has 140,800 retained frames; the controlled comparison
freeze remains 139,200 and must not be silently relabelled.

The main hydration trajectory completed 101 ps; two active forks add 5 ps each
so far. No qualifying attacking water was found. Deacylation chemical-path/US
release remains gated. In parallel, a new 24-unique-sequence LigandMPNN pilot
passed protections/ties and completed cross-scoring; prepare at most two
designs plus WT in a six-model matched prediction release. No RFD3 branch.

The new half-hour evidence watcher uses no LLM and emits only new decision,
completion or error notifications. From December, favor milestone reviews
over repeated GPT status polling. The following dated material is historical;
read only sections needed to resolve an explicit question.

**29 November, 16:10 EST execution update:** the three-coordinate US/MBAR
pipeline is qualified and **all 28 new histories are running concurrently**:
Verbena 16, Azalea four, DGX eight CPU cores, zero GPUs. Existing US continues.
The two targeted sets resolve early proton activation and the separated HG1
configurations, with all q_acyl/q_act/q_del restraints represented explicitly
in the mixed-bias MBAR matrix. Automatic 10/15 ps checkpoints combine the
28 new histories, 24 existing controls and frozen latest 122-history baseline
(174 total). The prior older-baseline comparison is preserved separately.
Next decisions depend on opposite-start agreement, physical-coordinate support,
native bias parity and overlap—not visual smoothness. Endpoint reference
extension and final convergence remain unresolved. See the
[live register](CURRENT_JOBS.md) and [protocol/qualification](NYL12_UPDATE_20261129.md#three-coordinate-launch--29-november-2026).

**29 November, 15:00 EST priorities:** resolve HG1-state branching with
targeted joint q_acyl/q_act/q_del sampling after production-analysis
qualification; native three-restraint energy/force parity has passed, but no
three-CV MD has launched. The rise near s=0.3 coincides with OG1→N-terminal
proton transfer before covalent addition. Endpoint ensembles are compressed
into the bounded progress coordinate's first/last bins; qualify geometry-based
reference extensions rather than imposing free-energy wells. Let the existing
24 pilots finish; use confined late controls to assess gap support and do not
automatically extend the four ineffective weak controls. Three qualified
exploratory design parents now cover s=0.421, 0.579 and the actual maximum bin
(parent s=0.687). Sequence-input preparation can proceed alongside sampling;
no converged barrier, verified TS or improved design is claimed. See the
[quantitative diagnosis and acceptance gates](NYL12_UPDATE_20261129.md#1500-est-decision-resolve-chemical-branching-and-endpoint-coverage).

**Current runs, tests and next checkpoints:** [canonical job register](CURRENT_JOBS.md).
Its dated inventory separates active sampling, automatic analyses, paused work
and completed checks; earlier execution-status entries below are retained history.

**29 November PMF corrective priority:** the reference path reverses by 155°
near s=0.538. The small feature near 0.55 disappears under the fixed smooth
path projection of the same MBAR weights; the early broad feature persists.
Treat coordinate artifacts and real hysteresis separately. Identical-bias
N-terminal-HG1 histories retain distinct N-terminal/leaving-group geometries,
and late-delivery bins still lack support. Qualify direct q_del sampling,
then assess opposite-start mixing, regional populations and correlation times.
Continue existing US; do not claim convergence from narrow conditional CIs,
an unchanged curve or visual smoothness. See the [corrective decision and
launch gates](NYL12_UPDATE_20261129.md#corrective-decision-separate-coordinate-artifacts-from-slow-sampling).
The smooth coordinate also compresses the endpoint basins; neither legacy
one-dimensional display is automatically qualified as the final mechanistic
reporter. Use full-coverage physical two-coordinate maps and explicit basin
populations to evaluate the corrective sampling. No new NEB is required.

**29 November checkpoint:** [current results and next actions](NYL12_UPDATE_20261129.md).
The updated relay pool includes all 122 histories and 135,200 retained observations;
projected maximum 26.672 kcal/mol, with matching conditional pointwise bootstrap
interval 26.351–27.004 at the peak bin (200 successful refits).
Support at s=0.2625 improved to weight ESS 259; late delivery at s=0.7625/0.8125
remains at ESS 3.36/2.14. A complete 2,704-frame movie is verified and published.
After PI inspection, all frames were globally reordered by actual measured s
(zero backward steps); window diagnostics use median measured s, preserving
native time order for statistical resampling. The point PMF is unchanged.
The failed delivery-data return monitor was repaired without changing MD.
All 12 primary standard/server versus Lightning/local models are physically
valid. WT seed 2802 gives two versus four Tier B sites; all other models give zero;
none has Tier A. Lightning/local is not yet a fully qualified replacement:
design ipSAE2 is lower and paired local MSA rows are query-only. Four cached-MSA
WT crossovers run in tmux; canonical inspection exports and tables are available.

**Predictor quality qualification — 28 November:** the PI requires a genuine
standard upstream Boltz/ColabFold-server baseline versus dedicated
LightningBoltz/local-MSA predictions. The older Pixi fork/custom precursor-MSA
cohort is a separate historical reference. A bounded WT/design03/design07 × two
matched seeds × two workflows comparison is released for isolated preparation
and tmux execution on idle Violet GPUs, preserving relay US and current packages.
Historical PA6 atom pLDDT is 13–28, retained as a diagnostic rather than a
rejection criterion. Both workflows require native ipSAE2 interface scoring
alongside chemical and catalytic-geometry assessment. No workflow substitution or design promotion is
qualified yet. See [protocol, confidence table and acceptance criteria](BOLTZ_LIGHTNING_QUALIFICATION_20261128.md).

**Matched WT/design03/design07 comparison complete — 28 November:** both WT
controls and both design03 predictions passed native/endpoint chemical checks
and force-converged. Each WT retains two positive-phi Tier A sites plus one
Tier B site; design03 has zero eligible sites in either seed. Both design07
raw predictions failed bond/stereochemical QC, so Amber was never launched;
their missing relaxed results are **not** evidence of inactivity. All 48
amide/site combinations were assessed for each physically valid model.

The executable reports 2.2.1 but comes from `RomeroLab/lightning-boltz`, branch
`dev-test`, commit `849ac3e77a4189ff8d8384da5f76dc10f010115e`. Earlier descriptions
as a standard upstream installation were inaccurate. Metadata predates these
campaigns, and current source hashes match the earlier audit; this finding does
not establish a recent software change or the cause of malformed coordinates.
Independent Gemmi parsing confirms the defects before conversion/Amber.
`--step_scale` is a documented CLI sampling option (Boltz-2 default 1.5), not a
YAML keyword; using 1.0 rescued WT examples but did not generally solve the issue.
The causal diagnosis remains open. Next controls use fresh preprocessing with
unchanged options/seeds; preprocessing RNG consumption must be accounted for
before attributing output changes to cache handling. No candidate MD promotion
is supported by this comparison; existing relay US continues.

Evidence: [24-site table and six exact inputs](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/step1p0_matched_20261128/comparison_final_20261128/README.md),
[software origin and limits](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/step1p0_matched_20261128/comparison_final_20261128/software_provenance.json).

**WT repair accepted; matched design03/07 campaign running — 28 November,
21:19 EST:** both WT controls at `step_scale=1.0` pass native and post-MM bond/stereochemistry
checks. Unchanged Amber minimization converged to RMS forces
**0.049982/0.044357 kcal mol⁻¹ Å⁻¹**. Each model has **two positive-phi Tier A
sites and one Tier B site** after relaxation. Design03 is running for both
matched seeds on Violet GPUs 0/1 (start 21:17:57 EST); design07 follows automatically
with the same scale of 1.0, physical QC and Amber protocol. Original failed attempts
are preserved. Relative engine filenames reuse prepared WT systems without
another prediction or LEaP run. Relay engines continue:34 Violet/57 Azalea/
22 Geranium at 21:19. No force-field/protonation or QM/MM/US inputs changed.
Evidence: [accepted controls and actual starts](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/step1p0_matched_20261128/root_acceptance_checkpoint.json).

**WT relaxation repair in progress — 28 November late evening:** the second
WT native prediction already contains 101 backbone bonds longer than 2 Å and
508 shorter than 1 Å, plus 70 inverted/75 nearly planar Cα centers and five
inverted/12 nearly planar Thr Cβ centers. Exact raw-to-canonical-to-LEaP tracing
shows preparation preserved the defect. WT seed01 and the crystal reference
pass these checks. The earlier coarse native assembly check was insufficient.

A 20-cycle double-precision GPU diagnostic lowered the initial positive energy
but did not repair covalent geometry; no longer minimization or chemical
acceptance is authorized by that diagnostic. The next bounded control retains
both fixed WT seeds, inputs, paired MSAs, checkpoint, physicality potentials,
three recycles and 200 steps, with explicit diffusion `step_scale=1.0` versus
the stock Boltz-2 default 1.5. This is an algorithm-stability comparison; its
success is unclaimed until native bond/stereochemical QC and matched Amber
checks pass. Any released design03/07 reruns must use the same qualified scale.
Violet GPUs are idle and locally validated; no DGX transfer is needed. Relay
US continues. See [diagnosis and execution evidence](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/wt_relaxation_repair_20261128/).

**Corrected WT Amber outcome — 28 November 2026, 20:38 EST:** both processes ended, but only
seed 2026112801 force-converged (RMS 0.04976 kcal mol⁻¹ Å⁻¹). Its AE/BF/CG/DH
sites are all positive-phi Tier A before and after relaxation; after φ is
+98.77/+89.25/+87.19/+89.52°, and OG1–C is 2.983/2.925/2.905/2.901 Å.
Seed 2026112802 has no positive-phi Tier A/B site and explicitly ended with
`REPEATED LINMIN FAILURE` at step 1597, RMS 875.63 and GMAX 30450.
Its zero process exit is not scientific success; it has no accepted optimized
endpoint. The two conditional design03/07 workers correctly recorded
`stopped_WT_gate`, with **zero design predictions launched**. Repair/qualify the
second WT minimization before releasing that matched comparison. Relay engines
remain active (Violet 34 including main hydration; Azalea 57; Geranium 22); no
worker was stopped or source changed for this check.

**Boltz protocol correction, 28 November evening (supersedes earlier design status):**
The PI requested comparison with established working inputs. Historical executed
mature eight-chain/four-ligand examples in enzyme-substrate-modeling and PA6
production configurations in redesigner-agent explicitly enabled
`--use_potentials`; the recent runner omitted it. `--no_kernels`, three recycles,
200 sampling steps, one sample per seed, protein entity mapping and checkpoint
were already consistent. Native failed CIFs contain nearly superposed folded
copies, so canonicalization did not introduce the clashes. The omitted flag is
a confirmed protocol regression. Both same-seed corrected WT native predictions
completed at 19:47 EST and passed the assembly gate, with zero interchain
heavy-atom contacts below 1 Å across all 12 chains. This resolves the severe
native overlaps in both tested controls; Amber force convergence and catalytic
geometry remain separate checks in progress. Prior unsteered WT/design results are diagnostic
and do not establish variant inactivity or a fair design ranking.

Two WT reruns with seeds 2026112801/2026112802 started on Violet GPUs 0/1 at
19:38:59 EST, using the same YAML/MSA/features/weights and restored potentials.
Two persistent followthrough workers perform native sequence/ligand and assembly
checks, canonicalization, ipSAE2 scoring and matched Amber relaxation. Eligibility
for the matched design03/07 follow-up requires both physical WT controls and at
least one positive-phi Tier A/B WT site. A separate immutable runner is now
released in two tmux workers, waiting for that decision before predicting
03 then 07 at the same two seeds. Failures preserve evidence and stop
progression. No active QM/MM or US source snapshot was changed.

The PI-approved four unguided PA6 L4 molecules remain intentional. Original
model30 used one L4 and contact restraints; those are not silently reinstated.
The physicality bundle supplies overlap penalties and lower bounds on separation
of identical-chain centers of mass, not exact tetramer coordinate symmetry.
Four new TS-like design parents (three actual PMF maximum-bin representatives,
one shoulder) passed native LigandMPNN parsing, protected-position/tie checks
and full trained-model forwards, including ligand-context sensitivity. This
qualifies inputs; it does not establish a PES saddle, PMF convergence or increased
activity. The existing 12 eligible sequences remain the current design pool.

Evidence: [historical protocol audit](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/README.md),
[corrected WT jobs](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/),
[new parent qualification](../design/nyl12_relay_ts_ensemble_20261126/templates/peak_bin_review_20261128/native_ligandmpnn_qualification/README.md).

**Latest whole-path sampling decision, 28 November evening (supersedes earlier execution status):**
The 12 new E–S attack-tail histories are running in Geranium tmux
`nyl12_attack_tail12_20261128`; four late-delivery histories are running in
`nyl12_delivery_support4_20261128`. Starts were 19:00 and 19:04 EST, respectively.
The launch check confirmed all 22 Sander engines (six older plus 16 new), with
native SCC progress and no reported fatal errors; the existing global source
hash is unchanged. All previous umbrella histories continue. These are targeted
support tests, not a converged PMF or validated activation barrier.

The complete 60-bin audit uses the authoritative edges **−0.25 to 1.25**
(width 0.025), not an inferred index-to-s mapping. Priorities are:

| Physical region / bin | Current primary support | Action |
| --- | --- | --- |
| E–S attack tail, s=0.2625/0.2875 | Weight ESS 1.71/2.72; maximum-frame fractions 74.2%/51.6% | 12 new histories: q_acyl=−2.30/−2.60 Å × q_act=−1.0/−0.8/−0.6 Å × two starts |
| Narrow feature s=0.5375 | ESS 76.17; maximum frame 10.67%; history ESS 2.86 | Continue existing histories; no new center here. Neighbors s=0.5125/0.5625/0.5875 have ESS 686/1,043/1,848; A030–A031 overlap is 0.197 |
| Late delivery s=0.7625/0.7875 | ESS 2.51/17.77; maximum frame 61.96%/15.26% | Four running histories: (q_acyl,q_act)=(0.75,1.30),(0.85,1.10) Å, each with two source lineages |
| Product projection tail s>1 | s=1.0875: ESS 8.44, 19 frames, 97.86% from one history | Beyond reference endpoint; actual acyl/protonated-leaving-group chemistry persists. Do not chase extrapolated plot tails solely because ESS is small; product ΔG convergence remains unclaimed |

Both additions use qualified **two-CV** native restraints, k=25 kcal mol⁻¹ Å⁻²
per CV with Amber E=k(Δq)² (no factor 1/2); **q_del is unrestrained** and all
three physical CVs and tracked proton owners remain monitored. The late-delivery
paired starts are D013/D012 at the first center and D013/D014 at the second.
The provisional three-restraint proposal was explicitly superseded before
release; its isolated class prototype is retained only as an unlaunched diagnostic.
No topology, charge, QM proton inventory or physical Hamiltonian changed.

Each new history has 5 ps equilibration and six 5 ps production blocks (30 ps).
The unchanged initial 5 ps production discard leaves five blocks/25 ps at the
final horizon. Fresh velocity seeds and independent upstream coordinates are
recorded. Own source snapshots avoid changing the global source pins of existing
jobs. Delivery preparation passed 22 focused tests, 87% integration coverage,
Ruff, exact source-frame/CV checks and native energy/gradient parity (<7×10⁻¹⁰).

The verified Geranium allocation is six older plus 16 new Sander workers (22),
leaving two CPU feeds for another user's GPU jobs on 24 physical cores. New work
uses nice 5 and OMP_NUM_THREADS=1, consumes no GPU, and does not modify old
source snapshots. The retained combined launch-health receipt records this check.
The pooled 122-history monitor targets common new-cohort production horizons
10/15/20/25/30 ps, retaining the older six histories' independent horizon and
actual baseline cutoffs. Point/support results may publish automatically;
conditional CI milestones 15/30 ps run sequentially. A first 10 ps production
comparison is initially estimated 8–10 h from launch, conditional on throughput;
this is not a promise of sampling convergence or a finished PMF.

Evidence: [global audit and final scope](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/README.md),
[delivery native acceptance](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/final_native_acceptance.json),
[prepared delivery manifest](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/prepared.json).

Both derived 122-history monitors are now running: point/support session
`relay_attack_tail_point_monitor_20261128` waits for all 16 new histories
at common 10 ps production; CI session `relay_attack_tail_ci_queue_20261128`
waits for the existing latest106 CI queue, then eligible 15/30 ps milestones.
No new pooled PMF has yet been published. See [monitor registration and protocol](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/attack_tail_extension_20261128/README.md) and [launch acceptance](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/attack_tail_extension_20261128/launch_acceptance.json).

**Discard-sensitivity diagnostic, 28 November evening:** prescribed analysis A
is unchanged (97,100 frames; maximum 26.505 kcal/mol). Full global connected
MBAR refits retaining all production from the existing 43 supplements give B
101,400 frames/26.531 kcal/mol; adding exact first 5 ps production from the six
new targeted histories gives C 102,000/26.543. All maxima remain at s=0.6875;
no CIs were computed for these diagnostic curves. Production follows actual
equilibration; these tests neither prove nor reject early-frame equilibration.
The early profile below s≈0.23 is essentially unchanged. The new six improve support
at s=0.2375 (B→C weight ESS 13.3→116.6), but s=0.2625 remains ESS 2.04 with
69.5% on one frame: q_acyl=-2.297 Å, beyond the new centers at -2 Å, transverse
1.873 Å. Joint three-coordinate/tail support remains unresolved; do not assign
the problem to q_del alone. Continue the existing six to the planned 10/15 ps
paired-start comparisons, then use the physical three-CV/transverse audit to decide
whether and where additional reactant coverage is justified. This diagnostic
does not justify another uniform extension without identifying the missing
coordinate coverage.
Evidence: [diagnostic plot/data](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/plots/relay_supplemental_discard_diagnostic_80ps_20261128.png) and [full audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/diagnostic_supplemental_no_discard_20261128/README.md).

**Current checkpoint, 28 November evening (supersedes execution status below):**
Here, a saved or historically “frozen” analysis snapshot means a fixed data
selection for reproducible comparison. The MD continues; this term does not
mean that additional atoms were immobilized. The PI requested a separately
labelled sensitivity analysis retaining the initial 5 ps of supplemental
production, including the six new boundary histories; the primary protocol
remains unchanged.

The frozen main 80 ps + 43-supplement pool contains **97,100 retained frames from
100 histories**; its provisional maximum is **26.505 kcal/mol at s=0.6875**.
All 57 main histories reach common 80 ps; all 33 grid histories reach 15 ps;
old four targets and old six mixing checks reach 30 ps. At s=0.2625/0.2875, weight ESS
is 1.71/2.72 and largest-frame weight 74.2%/51.6%, with weighted median transverse
separations 1.670/1.864 Å. Earlier corner-pileup checks did not explain the
whole early feature; projection mixtures and off-path configurations remain
unresolved. No sampling convergence or validated activation barrier is claimed.
Pooled conditional intervals are **in progress**. The inherited one-chunk gate
is stale: each grid history now retains two complete 5 ps chunks. Conditional
pointwise block-bootstrap intervals cannot establish ergodicity.

The six NEW Geranium boundary histories have accepted first 5 ps production
blocks, which remain excluded by the unchanged initial 5 ps discard. Their
600 raw frames contain 25 visits near the influential three-coordinate
configuration (±0.15 Å per coordinate), across four histories/all three centers,
versus two retained visits from one frozen-baseline history. This is initial
geometric coverage, not equilibrium support or initialization agreement.
Observed first 5 ps median walltimes are 2.679 h on Geranium versus 6.919 h for
Violet's 33 grid histories; different geometries/workloads prevent a controlled
hardware comparison. New dynamic latest100+6 monitors wait for common boundary
10/15/20/25/30 ps checkpoints, recording actual main horizons; conditional CI
is queued only at eligible 15/30 ps milestones. The separate frozen 70 ps
sensitivity monitor and all scientific MD remain unchanged.

All six WT/05/07 native predictions are complete. Actual native assembly/clash
screening rejects five (both WT, 05 seed 2026112802, both 07). The sole accepted
native assembly, 05 seed 2026112801, force-converged in Amber (RMS force 0.04995 kcal mol⁻¹ Å⁻¹,
4,972 steps), but has **0/4 positive-phi Tier A/B sites before and after**.
Invalid WT predictions are not evidence of WT inactivity. Preserve raw failed
native geometry separately from unavailable MM results. A second hardcoded
Amber seed validator was corrected; 29 focused tests passed with 97% coverage.
No candidate from this cohort establishes improved activity.

Evidence: [support audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/support_refresh_20261128_evening/README.md), [completed design comparison](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_followup_0507_20261128/amber_recovery_matched_seeds_20261128/comparison/README.md).

**Historical checkpoints below retain their original evidence dates.**

**Verified template exports and matched-prediction progress, 28 November
12:35 EST:** the corrected extraction and independent restart checks completed
with exit 0. Three actual maximum-bin representatives have s=0.687461,
0.695998 and 0.688329; the separately selected shoulder has s=0.420246.
Source coordinates/cell/frame/time, all five distances, three CVs and proton
inventory were verified, with no severe heavy contacts. They are chemically
plausible US TS-like candidates ready for native design-input parser/protection
qualification; they are not PES-saddle or sampling-convergence validations.
Artifacts and lead review are in
`templates/peak_bin_review_20261128/retry_native_hosts/` under the relay design
campaign. Peak OG1–C is 1.453–1.483 Å and scissile C–N is 1.783–1.849 Å;
HG1 lies between Nalpha (1.168–1.210 Å) and Nleave (1.490–1.517 Å). The shoulder
has OG1–C=2.050 Å and C–N=1.440 Å; do not label it a verified TI1 minimum.

Both WT native predictions completed; both design05 predictions are running and
both design07 predictions are queued. Amber begins after the native queue. Automatic reporting
will retain AE/BF/CG/DH before/after positive-phi Tier A/B and all 48 raw
site/ligand/amide combinations. No such final comparison is ready yet. Controller
and reporting hashes are unchanged; no deterministic workflow failure was found.
Current relay US and both boundary monitors continue; first common10 ps new
boundary production remains pending.

**Matched follow-up launched and template correction, 28 November:**
WT/relay_prot101_05/relay_prot101_07 use two fresh matched seeds
2026112801/2026112802. Both exact-query local MSA searches are running on
Violet; tmux `nyl12_0507_controller_20261128` waits, then owns all six native
predictions and matched Amber follow-through. The independent
`nyl12_0507_postprocess_20261128` watcher owns per-case native ipSAE2 and the
all-four-site comparison, retaining mapping/native/MM failures separately.
No new dependencies were added. All current relay US continues. Runner qualification passed 45 focused tests; new core coverage is
98.18%. Preserve the globally pinned preparation module; new seed handling is
an explicitly validated frozen-campaign source overlay. In parallel, select
an actual representative from the current PMF-maximum bin (0.675 ≤ s < 0.700)
as a required stratum, with separately selected earlier-shoulder representatives
(0.40–0.55). The earlier broad-range medoids cannot substitute for this gate.
These remain provisional TS-like templates rather than verified PES saddles.
The persistent analysis `nyl12_peak_bin_review_20261128` is selecting actual
maximum-bin/shoulder candidates from a frozen 75 ps pool. Exported coordinates,
protons, source times and reaction-coordinate identities must pass independent
verification before any new template is admitted to design. Original templates
and the authorized existing-sequence comparison remain unchanged.
The detailed selection correction is in NYL12_TS_ENSEMBLE_REDESIGN_PROTOCOL.md.

**Next actions after the 28 November readiness audit:** the main relay
collector has reached 75 ps/window (87,700 retained frames including the same
43 supplemental histories); its provisional projected maximum is 26.366
kcal/mol at s=0.6875. Peak-bin Kish weight ESS is 465.9, which does not count
autocorrelation-corrected independent samples. All six new Geranium histories
are running and the accepted-stage return/106-history monitors are waiting
normally for common 10 ps production. The controlled new-boundary comparison
keeps its original 70 ps baseline; it is separate from the evolving primary.

1. Preserve the active sampling. At the first 10/15 ps boundary checkpoints,
   compare the two E–S starting geometries at each center in the three physical
   coordinates, proton ownership, transverse distance, overlap, weight ESS and
   largest-frame/history contributions. Escalate persistent disagreement to a
   targeted coordinate/bias decision; do not add more windows speculatively.
2. In parallel, review the provisional TS-like ensemble against the updated
   dominant maximum and earlier competing region. Existing accepted parents
   01/03 originate at s=0.7253/0.6719 and bracket that maximum. Their geometry
   and representativeness should be checked before refreshing templates;
   neither whole-path convergence nor PES-saddle certification blocks the
   approved exploratory sequence pilot. Later publication claims retain the
   separate sampling, connectivity and stationary-point verification gates.
3. **Approved cohort, now launched (historical planning rationale):** WT plus
   `relay_prot101_05` and `relay_prot101_07`, with two fresh matched seeds
   (six predictions). The already-tested 03/06 both derive from parent01;
   07 introduces the best-ranked untested parent03 design, while 05 is the
   next-ranked untested parent01 sequence. Review full-sequence diversity
   before freezing selection. The completed preparation replaced the runner's hard-coded cohort/
   seed restriction with an explicit validated configuration and retained the
   original entry point and immutable earlier plan. Then use the same paired
   MSAs, four unguided L4 substrates, native-clash checks, canonicalization,
   Amber relaxation, positive-phi all-four-site geometry and supplementary
   ipSAE2 reporting. More seeds measure prediction sensitivity, not activity.
   No new candidates yet justify long MD or expensive QM/MM. Advance only a
   small structurally supported shortlist with matched WT controls. Preserve
   all 101 protections (including K156/L235), four-copy sequence ties and the
   current exclusion of RFD3; do not add an AF3/loop-indel branch now.

**WHAM/early-region diagnosis, 28 November:** finite-bin 3D WHAM and MBAR
reproduce the same early jaggedness (finest-grid maxima 26.284/26.280 kcal/mol).
Changing the estimator is not a remedy. The s≈0.26 bin is dominated 96.84%
by one young, accepted frame 1.67 Å off the reference path; its weight ESS is
1.07. Corner pileup explains only 0.179 kcal/mol of a 3.524 kcal/mol earlier
feature, whose remaining origin is unresolved. Continue existing sampling;
inspect physical-coordinate and path-distance distributions and initialization
consistency before assigning minima or changing the primary reported coordinate.
Preserve all data and the grid-origin sensitivity warning. The laptop movie
pull now transfers one complete immutable publication with content checks;
its obsolete mutable DCD-only transfer was removed and 11 regressions passed.


**Confidence scoring qualified, 28 November:** ipSAE2 0.1.11 is installed in
an isolated, locked uv environment at the reviewed Git revision. WT and
design 06 passed native-token mapping, all-four-ligand reporting and 896
independent directional numerical checks. Supplementary scoring uses a
separate postprocessing job; active Boltz/Amber and QM/MM/US inputs remain
unchanged. Scores describe prediction confidence, with no PA6-specific cutoff
or catalytic-activity claim. See [qualification and usage](IPSAE2_QUALIFICATION.md).

**Relay sampling update, 28 November:** the common analyzed main horizon is
70 ps across 57 windows. The new pooled fit includes all 43 eligible add-on
histories: 33 corrective activation windows at 10 ps, four targeted checks at
25 ps and six additional initialization checks at 30 ps. With the fixed 5 ps
discard once/history, the pool contains 82,000 frames and has a projected
maximum of 26.28 kcal mol⁻¹ at s=0.6875. The original 57-only estimate is 26.12;
its early/late maxima are 25.53/26.78. Neither estimate is accepted as a
converged activation barrier. Pooled uncertainty remains unresolved because
the new grid histories retain only one 5 ps block each; gray intervals in the
new comparison plot apply only to the original 57. All 33 grid and four target
workers continue on Violet; main continuation to 100 ps runs on Azalea. The
single 75 ps-complete main window waits normally for its 56 peers at the scheduler
barrier, without an error. Geranium's six 30 ps checks are finished.

The refreshed main VMD bundle covers70 ps/window with 1,596 frames and the
required camera/display policy. It explicitly includes the first 5 ps for
visual inspection, whereas PMF statistics discard them. Supplemental movies
remain separately identified. The unchanged movie API is
`vmd_progress/current/view_path.vmd`; the updated laptop pull now follows the
extended-current PMF monitor, not the stale60ps monitor. The readable dated
plot is `plots/relay_pooled_70ps_20261128.png` with matching PDF/CSV/JSON.

**Matched design comparison completed, 28 November:** all six Boltz predictions
finished. WT seed 20261126 relaxed to four positive-phi Tier A sites. Design
03 seed 20261126 relaxed to C/B/B/B (three Tier B), and its second seed has
no Tier A/B sites. WT seed 20261127 and both design-06 predictions have severe
interchain overlaps and were rejected before Amber. All three launched
minimizations force-converged. Neither design has demonstrated an improvement
over the accepted WT model. Native ipSAE2 is available for all six, with no
catalytic threshold; do not assign four unique occupied sites to an invalid
assembly. [All-site geometry and confidence report](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_matched_20261127/comparison/update_20261128/README.md).

**Latest PI clarification, 27 November:** The current design workflow excludes RFD3. Its candidate pool comprises the
12 fixed-backbone LigandMPNN designs from two chemically coherent MD-derived
TS-like parents, with the 101-position protection mask and identical sequences
across all four copies. Thermal conformational asymmetry is allowed; exact D2
coordinates are not imposed on MD snapshots. Parent acceptance independently
requires reaction mapping, proton inventory, ligand graph and catalytic geometry;
multiple chain conformations alone do not establish TS compatibility. Historical
RFD3 remodels and their 12 sequences remain diagnostic artifacts outside this
current pool; no replacement generation or RFD3 qualification is required.

Fixed-backbone LigandMPNN design followed by independent template-free,
paired-MSA Boltz prediction and matched Amber relaxation can assess
sequence-driven repacking and assembly; it does not promise improved activity.
Only clear evidence of a backbone limitation would motivate a future controlled
RFD3 comparison evaluating coupled perturbations of A/E, B/F,
C/G and D/H, with independent physical-movement, clash, assembly, fixed-context
and chemical checks. It is not implemented or qualified for production, and
exact coordinate symmetry is not a universal acceptance requirement.

QM/MM PMFs are **not prerequisites for experimental testing**. They are an
optional matched comparison before testing or a mechanistic explanation
afterward. PI nomination can proceed from the available structural/dynamic
evidence, with appropriate experimental controls and bounded claims.

**Sign correction, confirmed by the PI on 27 November:** the desired Boltz
orientation is **positive phi** under the unchanged project definition. The
earlier assistant claim that the target was negative was incorrect and is
withdrawn. Preserve all measured signs and historical cohort results. New
E–S selection must explicitly use `target_phi_sign=+1`, calibrated to
`approved_positive_pose_reference_20261127.json`; no phi restraint is added to
the ongoing reaction simulations.

Updated 27 November. This is the short operational plan. The mechanism roadmap
and manuscript retain detailed evidence and dated history; live JSON receipts
establish current execution. Do not reload the full project history for a
routine update. The objective is a defensible acylation pathway and a bounded
TS-ensemble redesign pilot, not a barrier adjusted to a desired value.

**Superseded next-round proposal, PI discussion on 27 November:**
The later explicit RFD3 exclusion above governs the current workflow; the
following proposal is retained as dated history, not an execution plan.
 keep every current
QM/MM, US and Boltz job unchanged. Prefer a small comparison of original
TS-like backbones versus gentle whole-assembly partial diffusion, allowing
active-site loops to move while retaining catalytic, maturation and assembly
anchors. Keep WT chain lengths and broad, four-copy-tied LigandMPNN sequence
freedom; no loop indels or de novo fold campaign. Qualify the global mobile
mask and resulting geometry before expansion. Retain TS-derived structural
input for RFD3; external crystal templates for prediction are a separate input.
The preferred next prediction screen is MSA-based and free of structural
templates, provided a matched WT control recovers the native pocket. Earlier
MSA-only WT failures remain a calibration limit, not design-inactivity evidence.
Test precursor-derived alpha/beta MSA pairing as one specific improvement;
retain eight mature protein chains in the structure prediction. Existing
independent alpha/beta MSAs cannot be paired by synthetic row-label matches.
The working local ColabFold installation and databases were recovered from
enzyme-substrate-modeling. A local 328-residue precursor search succeeded and
provided 1,387 valid homolog pairs; no installation, download or public-server
request was needed. Template-free WT controls passed native paired-MSA and
dummy-template feature checks and completed inference with exit 0 on the
authorized DGX GPUs 2/3 after the earlier queues finished. Both canonical
exports pass, and matched Amber follow-through is active in persistent tmux.
Before relaxation the seeds had 4/4 (one A, three B) and 0/4 positive-phi A/B
sites. The first is now independently accepted with four Tier A sites; the
second failed assembly/minimization, as detailed below. See [the verified local MSA
recipe](LOCAL_MSA_WORKFLOW.md). Use the current corrected six-model run as a retained diagnostic,
not an implicit decision to keep crystal templates in every future screen.


**Paired-WT Amber outcome, 27 November:** seed 20261126 converged at RMS
0.047399 kcal mol⁻¹ Å⁻¹ and retained four positive-phi sites, improving from
one Tier A/three Tier B before relaxation to four Tier A afterward. This is
an independently qualified WT baseline for the corrected sequence-only
24-sample pilot. Seed20261127 is a failed assembly control: the native model
has 576 interchain heavy-atom pairs closer than 1 Å (minimum 0.1225 Å). Amber
stopped with repeated line-minimization failure and RMS 53.676; its distorted
endpoint must not be continued or treated as relaxed. Preserve the failure
and do not claim two-seed reproducibility or use a mixed accepted bundle.
Future prediction screens must check severe interchain overlaps before
spending minimization time. Existing QM/MM and US jobs remain unchanged.


**Relay checkpoint, evening 27 November:** the current pooled fit is
`checkpoint_011_main60ps_supplement10`: 57 main histories at 60 ps, four earlier
checks and six Geranium checks, totaling 67 histories and 64,100 retained
frames. Its provisional projected maximum is 26.054 kcal/mol at s = 0.6875.
This is a point estimate; the main 57-only uncertainty band is not pooled
uncertainty, and convergence is not established. The six Geranium checks
are now included; none of the 33 corrective-grid histories is eligible yet.
First grid contributions are estimated for Saturday 28 November morning
(approximately 08:00–10:00 EST), with the planned full 100-history assessment
targeted Sunday night/Monday 30 November, subject to throughput and diagnostics.

The main movie is current at 60 ps/window (57 histories/6,840 frames). Its
automation does not include the new grid or Geranium histories; the older
supplemental export originally contained only four checks. Updated separate
post-discard old4/Geranium6 exports now contain 800/600 frames. Persistent
verification03 jobs and `relay_post5ps_index_collect03_20261127` own all-frame
source/time/coordinate/box validation, atomic publication, index and pull
updates. Original exports remain immutable; derived DCDs correct only cell
record ordering for VMD compatibility. These are two supplemental viewers,
not automatic movie coverage of all 100 histories. Grid export follows its
accepted-data threshold.

Azalea's original 57 histories completed 60 ps and have now resumed toward 100 ps.
The active Violet grid worker
has no safe block-drain/resume hook, so an ad hoc migration is not performed
while preserving all current sampling blocks. Its parent also owns reserved
paused jobs whose lifecycle must not be bypassed. Host-specific engine pins
differ. The prepare-only assessment is retained under
`analysis/activation_support_preparation_20261127/` in the relay campaign.
The resumed main 57 now utilize Azalea through the existing accepted-prefix
worker. Future grid workers should expose a tested drain-after-block and
restart interface.

## Priority 1 — finish the current relay sampling assessment

- Keep the existing central-amide relay Hamiltonian, topology, proton inventory,
  300 K protocol and movable region unchanged. No new NEB or mechanism branch.
- Main 57 histories are running 60→100 ps on Azalea (57 single-thread workers;
  56 logical CPUs, slight oversubscription avoids starving one window). Violet
  runs the 33 corrective
  grid plus four earlier checks; Geranium runs six independent-start checks.
  Planned pool: 100 histories, main 100 ps and supplements 30 ps each. The
  original main 60-ps analysis remains an immutable earlier checkpoint.
- The automatic eligible-data updater incorporates each accepted supplement
  after 10 ps production, discarding its first 5 ps once. Latest checked fit:
  main 60 ps plus four earlier checks and six Geranium checks, 67 histories,
  64,100 retained frames, projected maximum 26.054 kcal/mol at s = 0.6875. It remains unconverged and point-only;
  the displayed original-main confidence band is not pooled uncertainty.
- Geranium contributions are now included. Expected first grid contributions:
  28 November morning. Next common 65-ps main milestone is about four hours
  after the 02:52 UTC launch (roughly 02:00 EST on 28 November) ; 100 ps is projected
  in ~32 hours (roughly 06:00 EST on 29 November). The grid remains the slower cohort.
  Comprehensive corrected analysis is
  expected Sunday night/30 November, subject to measured throughput.
- Final assessment must include local/global overlap, physical-coordinate and
  projection sensitivity, weight support, proton inventories, temporal halves,
  independent starts and 5/10 ps block sensitivity. An operational precision
  goal is <1 kcal/mol late-checkpoint/initialization disagreement, accompanied
  by all other diagnostics; no single number proves convergence.
- If gaps/drift remain on 30 November, release the supported profile and an
  explicit unresolved-region/continuation list. Do not smooth away the problem,
  change discards to lower the barrier, or label a provisional profile converged.

Live source: `qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/`
`full_path_300K/analysis/current_eligible_progress_20261127/current/`.
Final source: the same campaign's `analysis/final_candidate_20261127/`
`monitor_state.json` and `watcher_job_attempt03/`. The tmux session is named
`relay_final100_geranium_20261127`; it is not a directory name.


## Priority 2 — qualify the audited 101-position design cohort

- **Current protections:** canonical 113, 156, 186, 221–235 and 272–276 plus M1 and
  the recurring inter-repeat contact mask. The union is 101 protected / 227
  variable precursor positions: 24 core policy plus 77 additional interface
  positions. K156 and L235 are fixed. The complete list/reasons/figure are in
  [the SI inventory](figures/nyl12_sequence_protection_20261127/SI_caption_and_inventory.md).
- **Negoro audit:** NylC K189A has cleavage-normalized hydrolysis activity
  ~0.6% of parent, supporting precautionary K156 retention. Exact Lys chemistry
  and transfer to Nyl12 remain unproven. Other catalytic/maturation counterparts
  in the 2012/2018/2023 papers are covered by the current mask; stability/
  processability modifiers are not automatically called essential. See
  [the gap-aware audit](nylc_critical_residue_audit_20261127.md).
- **Calibration:** paired-MSA template-free WT seed 20261126 converged at
  RMS 0.047399 and has four positive-phi Tier A sites. Seed20261127 failed
  assembly/minimization and remains excluded; no two-seed robustness claim.
- **Current execution:** `broader_pilot/k156_protected_pilot_20261127/`, session
  `nyl12_prot101_pilot_20261127`, owns a replacement 24-raw-sample run: six on
  each of two original and two historically accepted RFD3 parents, unchanged temperature/
  seeds/engines. Fresh 101-position flags and ONE frozen package serve both
  generation and scoring. All four TS and E–S native parser checks and GPU
  prerequisite passed. Generation and all cross-scores are complete. Review
  the existing 12 original-parent designs using their completed scores; the
  12 RFD3-parent designs remain outside the current baseline comparison.
  No regeneration or new scoring calculation is needed.
- The preceding 24 `relay_corr01_*` sequences all changed K156 and are
  ineligible. The score-only diagnostic was stopped after 118 evaluations;
  data/failures are preserved. Do not silently revert old sequences or
  reuse their identities for replacement designs. Earlier broad designs
  also remain diagnostics under restored 275–276 protections.
- **Next steps and budgets:** review the existing 12 original-backbone designs;
  no replacement generation or RFD3 qualification. Then small matched template-free
  Boltz cohort → canonical/clash checks → matched Amber relaxation → all 48
  positive-phi/Tier A/B measurements. Native-Thr similarity is diagnostic.
  At most two initial designs enter the matched two-seed WT/design prediction
  comparison; expensive MD is limited to two or three finalists and QM/MM/US
  further limited. No prediction, MD or QM/MM design campaign is automatically
  released by sequence likelihood. See the [full scripted protocol](NYL12_TS_ENSEMBLE_REDESIGN_PROTOCOL.md).
- Amber is the current matched relaxation backend. OpenMM is an available
  alternative that needs matched control qualification, not an extra mandatory
  step. No new loop indels, capped-force-field development or whole-assembly
  diffusion launch is included here.

## Register and assay rules

- PA6 L4 is a manageable local proxy for a longer, flexible polymer. L4 itself
  is observed as a product; its subsequent L4→L2+L2 turnover remains a hypothesis.
- Original contact-guided models and the current relay use C54–N59, between
  units 2 and 3: **L2+L2 for L4**. The newly relaxed WT controls use C55–N57,
  between units 3 and 4: **L3+L1 for L4**. Distinguish bond-unit indices from
  fragment lengths in every table. Record all candidate registers explicitly.
- Preserve the agreed general-cleavage objective: any internal amide can pass
  geometry screening. For direct comparison to an existing TS/path, retain
  its coherent register/atom map or explicitly rebuild the comparison. Do not
  reuse central-amide QM masks on a terminal-amide model or pool their PMFs.
- The manuscript reports PA6 L2/L3/L4, with L3 prominent. Its MRM list does not
  include a PA6 L1 target. Therefore unreported L1 is not proof that L1 was
  absent, and a finite-L4 split does not establish long-polymer selectivity.
- Lysate data have uncertain active-enzyme concentration; K59E duplicates are
  discordant. These measurements support provisional activity comparisons,
  not precise kcat/barrier calibration. Purified WT plus a few finalists and
  complementary amine-release assays remain the experimental follow-up.

## Loop and capped-model work: preserve context, limit new scope

- The qualified RFD3 partial-diffusion CIFs contain both loop regions, but
  their current fixed/mobile masks fix alpha 95–103 and beta 289–300 in all
  four copies. The 24 mobile residues are elsewhere in the pocket. Current
  remodeled parents therefore do not test remodeling of these loops. A
  subsequent fixed-length 95–103 experiment needs a revised native mobile
  mask, with its starting loop coordinates retained; no CIF deletion is
  required for this purpose. Keep predictor-template coordinate omissions
  and true sequence-indel/inpainting specifications distinct. No new RFD3
  run is launched while the corrected six-model screen is in progress.
- First true loop-length target: **WT residues95–103**; next **289–300**.
  In the observed A/E pocket these are neighboring D-alpha and F-beta loops,
  respectively. Keep tetramer context and exact four-copy sequence edits.
- Historical loop/tail-omitted CIFs are inventoried in
  `docs/evidence/commercial_polyamides_20261127/loop_mask_template_inventory.json`.
  Their filenames are not exact mask definitions; some omit additional loops
  or contain PEG/water. Reuse the strategy through explicit audited masks.
- Defer new length-changing RFD3 runs until the present design screen is read.
  If essential, qualify one 95–103 loop insertion/deletion arm; do not start
  289–300 simultaneously. Regenerate WT-reference/design/Amber mappings,
  protections, cleavage/terminal-charge maps and topology indices before use.
- Preserve the existing capped/register model collections. Legacy capped GAFF
  payloads exist; their exact historical charge method is not yet certified.
  They are not equivalent to the high-quality modular RESP/GAFF2 release.
  No new capped RESP parameterization or capped MD/PMF comparison before
  30 November. Do not mix charge/FF releases in quantitative comparisons.
- Defer deacylation expansion, broad new protonation/pKa campaigns, LLM
  benchmarks and agentic-system expansion. Preserve all existing results.

## Deliverables and usage after the deadline

By 30 November: supported acylation PMF plus convergence audit; chemically
mapped, clustered TS-like design ensemble with validation status explicit;
bounded design-model results and a justified shortlist or documented no-pass
outcome; updated manuscript/SI and presentation. A verified first-order saddle
or equilibrium TS ensemble must not be claimed without its own validation.

From 1 December, target approximately tenfold less AI usage through scripted
execution and event-driven review. This is an operating target, not a billing
guarantee: keep deterministic tmux controllers/analysis running; use concise
JSON/status receipts; consult this brief and changed evidence first. Reserve
LLM review for milestones, failures and PI decisions. Do not run an autonomous
LLM reasoning loop or repeat completed software/resource audits. Delegate only
bounded tasks when total cost/quality improves, without full-history forks.
Keep the append-only action journal and immutable scientific provenance.

Evidence: [manuscript extraction](evidence/commercial_polyamides_20261127/),
[design policy](design_ranking_and_iteration_20261022.md),
[mechanism evidence/roadmap](NYL12_MECHANISM_ROADMAP.md),
[SI methods and diagnostics](../manuscript/SUPPORTING_INFORMATION_DRAFT.md).
