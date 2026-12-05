## Design-pose failures were not accompanied by gross scaffold deformation

The completed WT trajectory confirmed that alpha-tail residues F226/W227
contact PA6 during dynamics. Their heavy-atom contact occupancies within 4 Å
were 50.90% and 51.55% across four occupied sites. In the 3,130 site-frames
meeting the any-amide OG1–C distance diagnostic, occupancies remained 42.56%
and 48.21%. Most contacts involved the aromatic sidechains; no sampled
distance between PA6 and residues 221–232 or L235 was below 2 Å. L235 had no
4 Å contact and only 0.125% occupancy within 5 Å. Thus the proposed tail
release opens direct pocket-sidechain choices, whereas an L235 effect would
be indirect in this trajectory. These contacts coexist with close substrate
approach and do not establish lethal occlusion. Their net contribution to
binding or turnover requires a matched mutation test and processing assay.

The complete 24-sequence pool retained all 101 protected positions and four-copy
sequence ties, with 98–111 substitutions per precursor. Full-length WT identity
was 66.16–70.12%; identity over the 227 mutable positions was 51.10–56.83%.
The native LigandMPNN run used the ligand-aware checkpoint with ligand and fixed
sidechain context enabled, at temperature 0.1. The tied sampling weights selected
the actual substrate-containing protomer. Native processed WT and design MSAs
each contained 8,192 rows; the failed designs did not show a depth collapse.

The broad global mask nevertheless allowed few first-shell changes. Depending
on the parent, 77–85% of reactive-protomer residues within 4 Å of PA6 heavy atoms
were protected, leaving only two or three mutable contacts. At 6 Å, 71–74% were
protected, leaving six or seven mutable positions. This identifies a possible
design-scope mismatch, without demonstrating that specific protections should
be removed. A retained PA6-only coordinate-perturbation control established
that the trained model's predictions were sensitive to the actual substrate.

Protein confidence was comparable across sequences: atom-weighted native protein
pLDDT was 74.69–74.80 for WT and 74.96–76.05 for the designs. Ligand-interface
confidence was lower for design22, but the overlap between WT and design04 did
not supply an activity-calibrated classifier. After matched Amber relaxation,
backbone RMSD to the same maximum-bin parent was 2.44–2.63 Å for WT,
1.99–2.18 Å for design04 and 2.52–2.61 Å for design22. At the reactive A/E site,
the corresponding catalytic heavy-atom RMSDs under the common backbone fit were
0.88–1.08, 0.89–0.96 and 0.67–0.78 Å. Thus the large ligand-contact failures did
not require gross destruction of the protein scaffold or catalytic core.
These static comparisons do not determine whether the sequences have inferior
binding energetics or the independent predictions missed productive ligand
poses. Only two designed sequences were modeled; no experimental binding or
activity failure is inferred. Full four-site and all-parent data are in the
[diagnostic Supporting Information](SUPPORTING_INFORMATION_DRAFT.md#sequence-and-structural-diagnosis-of-the-first-design-screen).

## The first three-state design pair did not improve relaxed catalytic geometry

The two selected LigandMPNN designs, relay20261129_04 and relay20261129_22,
were compared with WT using two matched Boltz seeds per sequence. All six
predictions passed native covalent, stereochemical and assembly checks, and
all six unrestrained Amber minimizations converged, with final RMS gradients
of 0.0440–0.0497 kcal mol⁻¹ Å⁻¹ and retained endpoint chemical/assembly
validity. WT seed2026113001 improved from two Tier B sites to two Tier A
sites (AE and CG). WT seed2026113002 and all four design models had no
assigned positive-phi Tier A/B site after relaxation.

Design04 seed2026113001 retained suitable attack distances, angles and signed
phi at all four sites, but the Asn186 ND2–substrate carbonyl O distance remained
4.20–4.83 Å, exceeding the 4.0 Å Tier B limit. Its second seed had displaced
substrates (OG1–C 6.88–6.94 Å) and unsuitable phi. Both design22 seeds lacked
the attack and oxyanion-contact geometry; OG1–C distances were 4.60–5.45 Å
and Asn186 contacts were 6.75–7.92 Å. These are pose-compatibility failures
despite valid chemistry and force convergence; they do not establish an
experimental loss of activity. No design is supported as superior to WT by
this small structural comparison. Confidence values and all four sites are
reported in the [Supporting Information](SUPPORTING_INFORMATION_DRAFT.md#supplementary-six-model-automatic-design-followthrough--29-november-2026).

## Early proton activation and endpoint compression require separate treatment

In the 139,200-observation pool, the BGP profile rises by 8.07 kcal/mol between
s=0.2875 and 0.3125. Weighted median OG1–HG1 and N-terminal N–HG1 distances
change from 1.004/1.881 Å to 2.115/1.040 Å, respectively. The substrate C–N
bond remains intact (1.368/1.357 Å), while C–OG1 remains noncovalent
(3.752/3.177 Å). This feature therefore accompanies proton transfer before
covalent addition. However, one history contributes 70.8% of activated-bin
weight without observed HG1-owner transitions; equilibrium activation
thermodynamics cannot yet be assigned from this feature.

The absence of a resolved initial well does not establish instability of the
E–S complex. Of the geometrically defined E–S contact population, 90.97% maps
to the first bounded BGP bin; 99.07% of the product population maps to the last.
Reference coverage of the physical endpoint basins must therefore be extended
and qualified before final basin-referenced interpretation. The coordinate
must not be selected to enforce a well or a lower barrier.

Three structures at BGP s=0.420701, 0.578820 and 0.687415 have passed native
LigandMPNN input qualification. The last lies inside the actual current
maximum bin; the others represent chemically distinct shoulder configurations.
They are exploratory multistate design inputs, not verified stationary points
or an established transition-state ensemble. Sampling convergence and candidate
activity remain separate acceptance questions.

## Persistent PMF features include a projection artifact and slow reorganization

A 155.33° reversal of the reference path near s=0.538 coincides with the small
local feature near 0.55. Exact-vertex observations supply 20.9% of the weight
within ±0.0125 of that vertex. The feature is absent from the previously fixed
differentiable projection of the same globally reweighted observations.
Thus its appearance alone does not establish a second chemical barrier or an
intermediate. A broad early feature persists, with HG1 still bound to OG1;
this region includes nonreactive rearrangement rather than monotonic chemical
progress. More sampling need not flatten a genuine configurational feature.

Separately, two original/late-start pairs under identical umbrella potentials
retain different N-terminal/leaving-group geometries, with q_del histogram
intersections of 0.032 and 0.000. This is evidence of unresolved orthogonal
sampling. The provisional 26.672 kcal/mol maximum and its conditional interval
therefore remain insufficient to establish a converged activation free energy.
The corrective investigation targets the missing geometric coordinate, while
retaining all original observations and the primary profile.

Three full-MBAR initialization/transient stress tests changed the fixed
s=0.6875 estimate by +0.230, −0.148 and +0.112 kcal/mol, while early/mid local
feature contrasts changed by ≤0.00375 kcal/mol. All three fits remained
connected. These bounded perturbations preserve the jagged feature and
support the coordinate-geometry diagnosis; they do not establish equilibrium
or eliminate the separately observed starting-structure dependence.

## Complete pooled relay profile and predictor qualification — 29 November

With all 122 histories, the projected PMF maximum is 26.672 kcal/mol at s=0.6875
relative to the fixed s=0.0125 reference (135,200 post-discard observations).
Weight ESS at s=0.2625 increased to 259, while late-delivery bins s=0.7625 and
0.8125 remain dominated by few configurations (ESS 3.36 and 2.14; largest-frame
weights 53.15% and 68.20%). The new delivery histories mostly sample downstream
(median s=0.893–0.909), so additional time with their current centers cannot be
assumed to repair the missing delivery-coordinate support. All 200 matching
bootstrap refits completed and remained connected. At the fixed peak bin,
the conditional pointwise 95% interval is 26.351–27.004 kcal/mol; equilibrium
and a converged barrier are not established. The complete movie contains
2,704 snapshots from all 122 histories.
Within-history chronological-half refits gave projected maxima of 26.331 and
26.992 kcal/mol at the same progress bin. Reordering the diagnostic displays
and movie did not change the full-pool PMF or weights; the temporal difference
and remaining poorly supported delivery bins preclude a convergence claim.

Both predictor workflows completed six of six physically valid models. No
native Tier A site was found. WT seed 2026112802 has two Tier B sites with
standard/server and four with Lightning/local; the remaining WT seed and both
designs 03/07 have no assigned Tier A/B sites. Design ipSAE2 is consistently
lower with Lightning/local, whereas WT depends on seed. Native local MSAs
contain only paired query rows, in contrast to thousands in server MSAs;
this confounds inference-code and MSA effects. Four WT cached-MSA crossover
controls completed: server-MSA cases agree closely, but local-MSA cases diverge
despite identical saved alignment/processed payloads. Effective feature/RNG
handling remains under investigation. Lightning is not yet qualified as a complete
replacement for standard/server; no design activity ranking follows. PA6
pLDDT alone is not a rejection criterion. See the
[full tables, source records and support interpretation](../docs/NYL12_UPDATE_20261129.md).

## Predictor confidence limits PA6 pose interpretation — 28 November

The historical six-model Lightning-fork/local-MSA cohort had atom-weighted
protein pLDDT of 70.9–71.5 (WT), 69.6–70.4 (design03) and 51.6–53.1 (design07).
Corresponding PA6 values were 21.3–28.1, 19.9–20.3 and 13.0–14.1 on the
0–100 scale. Global ipTM ranges were 0.453–0.460, 0.471–0.472 and
0.314–0.320, respectively. PA6 pLDDT is descriptive and is not a rejection
criterion. Interface-specific ipSAE2, chemical validity and mapped reactive-amide
geometry are assessed together; whole-ligand uncertainty need not imply an
incorrect reactive-amide pose. No experimental bound-PA6 reference is available. Design07
also failed raw chemical QC. WT's geometric passes therefore establish
plausibility in these samples, not demonstrated prediction accuracy or
catalytic improvement. The requested upstream/server versus Lightning/local
comparison is a new qualification, with results pending. See the
[confidence and protocol table](../docs/BOLTZ_LIGHTNING_QUALIFICATION_20261128.md).

## Completed matched structure-prediction comparison — 28 November

All six predictions finished under the same installed LightningBoltz dev-test
implementation and sampling options. WT and design03 passed chemical checks
and force-converged; design07 failed raw bond/stereochemical QC before Amber.
Post-relaxation positive-phi assignments, with canonical sites A–D:

| Sequence | Actual seed | A | B | C | D |
| --- | --- | --- | --- | --- | --- |
| WT | 2026112801 | B | none | A | A |
| WT | 2026112802 | A | A | none | B |
| design03 | 2026112801 | none | none | none | none |
| design03 | 2026112802 | none | none | none | none |
| design07 | 2026112801 | not relaxed | not relaxed | not relaxed | not relaxed |
| design07 | 2026112802 | not relaxed | not relaxed | not relaxed | not relaxed |

No structural advantage for design03 is demonstrated in these two samples;
invalid design07 predictions cannot establish enzyme inactivity. Independent
Gemmi parsing confirms severe raw design07 defects. The underlying inference
cause is unresolved. Installed distribution metadata identifies RomeroLab/
lightning-boltz commit849ac3e77a4189ff8d8384da5f76dc10f010115e despite version2.2.1;
this is a source-attribution correction, not proof of a recent software change
or a causal explanation. Exact inputs, full48-combination measurements and
strict QC are in [the final comparison](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/step1p0_matched_20261128/comparison_final_20261128/README.md).

## Superseding native-prediction protocol audit — 28 November late evening 2026

An audit against established working examples identified an omitted
`--use_potentials` flag in the recent runner; `--no_kernels` was already retained.
The rejected predictions contain folded repeated protein chains nearly
superposed in the original native coordinates, before canonicalization or Amber.
Good and bad recent WT models share actual identity/MSA tensors, Boltz 2.2.1
and the same checkpoint. The mature eight-chain identity/indexing and symmetry
representation also match the known working four-NMA unrestrained example.
This identifies a protocol regression; the previous off-protocol design
comparisons remain diagnostic and cannot establish WT/design inactivity or
improved activity.

Two corrected same-seed WT native runs were launched to restore the established
setting. Both passed the native identity/assembly gates, with zero interchain
heavy-atom pairs below 1 Å and connected eight-protein-chain contact graphs.
This rescues native assembly in both tested seeds; canonical 48-amide/four-site,
ipSAE2 and Amber checks remain in progress. Force convergence and catalytic
utility remain unclaimed. The current four unguided L4 inputs intentionally differ from the
historical one-L4 contact-guided model30 input; the positive-phi policy is
unchanged. Evidence: [protocol audit](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/README.md) and
[released follow-through](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/phase2/release_manifest.json).

Separately, all four additional parent structures passed native LigandMPNN
input and full-forward qualification: three projected-maximum-bin frames and
one earlier shoulder (4/4). These are qualified design inputs, not verified
stationary transition states or a verified TI1. No new sequences were generated;
the original 12-sequence pool remains unchanged. See [readiness](../design/nyl12_relay_ts_ensemble_20261126/templates/peak_bin_review_20261128/native_ligandmpnn_qualification/readiness.json)
and [native forward acceptance](../design/nyl12_relay_ts_ensemble_20261126/templates/peak_bin_review_20261128/native_ligandmpnn_qualification/full_forward_acceptance.json).

## Current sampling and matched design checkpoint — 28 November evening 2026

## Matched supplemental-discard sensitivity — 28 November 2026

With the same 80 ps original-window observations and initial 5 ps original-window
discard, the prescribed 100-history profile A (97,100 frames) has maximum 26.505
kcal/mol. Retaining all supplemental production gives B 101,400 frames/26.531;
adding the six new targeted histories' exact first 5 ps gives C 102,000/26.543.
All full global MBAR fits are connected and peak at s=0.6875. These are
point-only discard diagnostics; A remains primary. The early feature below
s≈0.23 changes little. At s=0.2375, B→C weight ESS improves 13.3→116.6; at
s=0.2625, C remains ESS 2.04 with 69.5% weight on one frame, q_acyl=-2.297 Å
and transverse distance 1.873 Å, beyond the new centers at q_acyl=-2 Å.
Additional observations alter which tail/history dominates without resolving
joint physical-coordinate support. This does not establish an isolated q_del
problem or a converged intermediate. See [diagnostic plot/data](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/plots/relay_supplemental_discard_diagnostic_80ps_20261128.png) and [full audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/diagnostic_supplemental_no_discard_20261128/README.md).

The frozen 100-history pool now contains 97,100 retained frames (main 57 at 80 ps,
33 grid histories at 15 ps, old four plus six checks at 30 ps). Its provisional projected
maximum is 26.505 kcal/mol at s=0.6875. Early bins s=0.2625/0.2875 remain weakly
supported (weight ESS 1.71/2.72; largest-frame shares 74.2%/51.6%; weighted median
transverse distances 1.670/1.864 Å). A prior corner-pileup contribution did not
explain the full feature. The original 57-only 80 ps early/late maxima differ
by 1.318 kcal/mol. Conditional pooled intervals are being computed; two retained
5 ps blocks per grid history permit the calculation but do not establish
stationarity, ergodicity or a validated barrier.

The completed fresh two-seed WT/05/07 comparison rejects five native assemblies
for actual clashes: both WT, 05 seed 2026112802 and both 07. Only 05
seed 2026112801 enters Amber and force-converges (RMS force 0.04995 kcal mol⁻¹ Å⁻¹; 4,972 steps), with
zero of four positive-phi Tier A/B sites both before and after relaxation.
Invalid WT assemblies cannot establish WT inactivity; the result supports no
improvement claim. Raw rejected native geometry is retained separately from
unavailable MM measurements.

Evidence: [support audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/support_refresh_20261128_evening/README.md), [completed design comparison](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_followup_0507_20261128/amber_recovery_matched_seeds_20261128/comparison/README.md).

**The analyses below retain their earlier dated checkpoints.**

## WHAM comparison and unresolved early projected-PMF structure — 28 November 2026

Finite-bin WHAM reproduces the early jagged structure in the matched displayed
pool. The maximum is 26.2837 kcal/mol for a 0.0125 Å physical-coordinate grid,
compared with 26.2800 for MBAR; both occur at s=0.6875. Early-bin differences
are at most 0.0994 kcal/mol at that grid origin. Shifting the finest grid changes
one poorly supported bin by 0.1232 kcal/mol, exceeding the predeclared 0.1
numerical diagnostic. Agreement of estimators therefore does not certify
sampling convergence or chemical intermediates.

At s=0.2625, 864 saved frames yield weight ESS 1.066: one accepted, SCC-converged
frame at production age 7.60 ps carries 96.84% of the bin probability. It is
1.670 Å from the reference path in the three-coordinate metric. More than
99.8% of weighted probability in neighboring s=0.2375–0.2875 bins comes from
short new-grid histories, so extending older main histories provides little
new information there. The raw coordinates and weights are not evidence of
an electronic-convergence failure and the frame was not removed.

Physical distances identify that dominant observation (s=0.254986, histogram
center 0.2625) as reactant-like: OG1–HG1=0.9521 Å,
HG1–leaving-N=4.1486 Å, Nalpha–HG1=1.7658 Å, OG1–C=3.3707 Å and
scissile C–N=1.3690 Å. These distances show neither completed proton transfer
nor nucleophilic addition; they do not measure bond order. In the neighboring
s=0.2875 bin, 90.327% of raw frames place HG1 nearest Nalpha, but that
population carries only 0.13797% of unbiased weight; OG1-bound HG1 accounts
for 99.862% of weighted mass. Projected s therefore mixes different local
geometries, and numerous biased observations need not provide reweighted
support. Across s=0.1125–0.1625, weighted mean OG1–C increases from 2.5205
to 2.8989 Å while O–H remains near 0.995 Å and C–N near 1.37 Å, consistent
with nucleophile retreat without proton transfer in that comparison. The
corrective grid's lowest q_acyl center (-1.75 Å) does not encompass the
dominant frame's q_acyl=-2.0018 Å as a center; extending older main histories
alone does not guarantee repair. Kish weight ESS describes weight
concentration, not a count of independent configurations.

The measured vertex pileup at s≈0.1566 contributes only 0.179 kcal/mol of the
3.524 kcal/mol drop from s=0.1125 to 0.1625. It cannot explain the entire early
hump; that peak itself has weight ESS 110. A smooth path-coordinate diagnostic
retains a shallower hump and a strongly varying gradient. Conditional physical
proton-transfer profiles lack the same dip, including after expanding their
conditioning boundary to include the dominant frame. These comparisons show
coordinate/conditioning sensitivity, rather than proving or disproving a real
basin. The remaining feature is unassigned. Path-distance and physical
multidimensional free-energy diagnostics, continued corrective sampling and
independent initialization checks remain necessary before mechanistic claims.

## Relay US checkpoint including supplemental histories — 28 November 2026

The current pooled estimate combines 57 original windows at 70 ps with 33
corrective activation histories at 10 ps, four targeted histories at 25 ps and
six additional initialization checks at 30 ps. These 100 histories represent 92
unique bias potentials; repeated biases retain independent source lineages.
After the fixed 5 ps production discard once/history, 82,000 frames enter the
same source-parity-validated global MBAR estimator. The projected maximum is
26.28kcal mol⁻¹ at s=0.6875, compared with 26.12 kcal mol⁻¹ for the original 57
alone. These are provisional projected maxima, not validated kinetic barriers.

The 33 new grid histories each retain only one 5 ps block, preventing the planned
pooled block-bootstrap qualification. The displayed gray 95% interval therefore
belongs only to the original 57-window fit. At the fixed maximum bin that
conditional interval is 25.69–26.60 kcal mol⁻¹; it is neither a simultaneous
profile band nor an interval for a selected activation barrier. Early/late
original-window maxima remain 25.53/26.78 kcal mol⁻¹, and some initial-region
bins have weight ESS near unity. Supplemental histories change the early
profile more than its dominant maximum. Continued sampling and orthogonal/
initialization checks remain necessary; no convergence claim is made.

## Matched WT and first two original-backbone designs — 28 November 2026

Six template-free, paired-MSA Boltz models compared WT with `relay_prot101_06`
and `relay_prot101_03` at two matched seeds and four unguided L4 substrates.
All predictions completed. Severe interchain-overlap screening rejected WT
seed 20261127 and both design-06 models before Amber (591, 535 and 641 heavy-atom
pairs below 1 Å, respectively). These are invalid predicted assemblies, not
experimental evidence of instability or inactivity. Three accepted assemblies
completed unrestrained minimization with final RMS gradients 0.0450–0.0496
kcal mol⁻¹ Å⁻¹.

The accepted WT seed changed from A/A/B/B to A/A/A/A across canonical sites
A/E, B/F, C/G and D/H. Design 03 seed 20261126 changed from B/A/A/A to C/B/B/B;
its other seed lacked positive-phi Tier A/B geometry both before and after
relaxation. Thus these first two designs show no demonstrated geometric gain
over the accepted WT control. Both model-seed dependence and failed controls
limit sequence-level conclusions. Scores for all four native ligands and
protein interfaces are retained with their explicit mappings. Whole-ligand
ipSAE2 values remain low across the cohort and are supplementary confidence
measurements, without an activity cutoff. The [complete table and source-bound
report](../design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_matched_20261127/comparison/update_20261128/README.md)
include all four sites, unassigned invalid endpoints and both seeds.

## Supplementary prediction-confidence qualification — 28 November 2026

The isolated ipSAE2 implementation passed native-input mapping and numerical
checks on WT and design 06, retaining all four PA6 ligands and both score
directions. Whole-ligand protein-aligned scores were low in both predictions
(WT 0.0145–0.0264; design 06 0.0093–0.0171 in one matched seed). These values
describe uncertain whole-ligand placement and do not establish relative activity
or invalidate a specific reactive-amide geometry. They remain supplementary to
the positive-phi geometry and physical checks; no catalytic cutoff was calibrated.
The [SI](SUPPORTING_INFORMATION_DRAFT.md#supplementary-ipsae2-qualification--28-november-2026)
retains all scores and technical acceptance tests.

## Qualification of the redesign prediction workflow — 27 November 2026

The PI-approved target pose corresponds to positive signed Herschlag phi
under the unchanged atom-order convention. Earlier descriptions of a selected
negative-phi cohort as the desired “flipped” pose are superseded for prospective
design selection; their numerical observations are retained as historical
cohort results. Pose direction is now tied to an explicit coordinate reference.

The subsequent six-model loop-masked pilot completed prediction and
unrestrained relaxation. Original WT seeds yielded zero and two positive-phi
Tier A/B sites, whereas both relay_02 and both relay_23 seeds yielded none.
An audit of actual template features found that all six used identical
conditioning tensors but failed the intended alpha95–103 omission. The
initial apparent WT-only difference was confined to nominal alignment-record
boundaries, which the native featurizer did not enforce. These observations
therefore describe the shared original conditioning and do not qualify the
intended loop-masked experiment. Corrected inputs for the same six cases now
pass full native-dataset feature qualification against an independently
indexed reference. Prediction and identical relaxation are being rerun; no
corrected comparative outcome is yet available.

Four unguided, unrelaxed WT controls (two seeds each in AF3 and Boltz-2,
query-only protein MSAs, no templates or substrate contact restraints)
completed inference and passed protein/ligand atom-inventory acceptance.
Protein-only interface contacts uniquely identified the four physical
alpha–beta pairs independently of ligand placement. Nevertheless, none of
the 16 assigned sites, or any of the 192 internal-amide/ligand/site
comparisons, met even Tier C geometry. The protein-only Phe113 backbone N
to Asn186 ND2 separation was 9.92–20.34 Å across predictions, compared with
3.83–3.88 Å in the four n12c sites. Thus this control protocol did not recover
the native catalytic pocket; it is not yet a suitable basis for rejecting
designed sequences. These controls are nested static model observations,
not independent activity measurements. Protein-MSA/template conditioning
requires a separate controlled test; no particular cause is established.
Methods, complete distances/angles and qualification limits are in SI S10.

Both subsequent protein-MSA controls completed inference and canonical
coordinate/metric roundtrips but produced zero assigned Tier A/B sites.
Protein-only template controls were therefore prepared as a bounded
follow-up; these preserve observed crystal coordinates and missing-residue
gaps while leaving PA6 unguided. They do not yet establish a prediction
protocol suitable for variant ranking. Both 5 Å RFD3 parent exports subsequently
passed the historical graph, coordinate, stereochemistry, closure and clash
audits, and the 24-sequence exploratory pilot completed native cross-scoring.
Those receipts establish acceptance only within that historical audit scope;
they do not qualify a production RFD3 workflow. The current protocol excludes
RFD3 and retains only the 12 original MD-backbone sequences for triage. The
12 remodeled-parent sequences and prior local remodels remain diagnostics.
The later exact A/E-copy projection produced 10 contacts below 1 Å and a
maximum tail displacement of approximately 17.5 Å; this preparation audit and
the E233-mapping CPU preflight failures were not native RFD3 scientific
failures. No GPU qualification of that proposed arm ran (see
[the retained qualification audit](../docs/RFD3_SYMMETRY_QUALIFICATION.md)).

Matched, fully unrestrained Amber minimization of the protein-template WT
controls subsequently converged to RMS gradients of 0.047702 (AF3) and
0.045807 (Boltz) kcal mol⁻¹ Å⁻¹. All four Boltz sites changed from rejected
to Tier A geometry, with OG1–carbonyl-C distances 2.911–2.970 Å, attack angles
100.46–108.26° and both oxyanion-hole contacts 2.842–2.994 Å. In contrast,
AF3's four initial Tier C sites all rejected after relaxation, with lower
attack angles and weakened Asn186 contacts. The selected amide identities
were unchanged; exhaustive analysis of all 48 combinations agreed with the
assigned-site result. Boltz retained positive signed phi (+84.20 to +88.23°),
whereas AF3 retained negative phi. These are direction-dependent geometric
outcomes rather than evidence of a lower activation barrier or enhanced
activity. They also show that generic Tier A acceptance and a preference for
one signed-phi orientation are separate criteria. Details are in SI S10.

## Current relay-path assessment — 27 November 2026

The first supplemental pooled reconstruction combines the main 57 histories
at 50 ps with four completed 10 ps checks (61 independent histories and 59 distinct
bias potentials). Its maximum is 25.913 kcal/mol at s = 0.6875, nearly unchanged
from the main-only estimate. Newly added histories each retain only one 5 ps
block after the fixed initial discard, so a defensible pooled block interval
is not yet available; the main-only band is identified separately. The 33-grid
and six additional initialization histories do not yet contribute eligible
production data. This point-only progress fit therefore neither resolves the
early projection/sampling issues nor establishes a converged free-energy
barrier. Data sources and prospective incorporation are described in SI S11.

The latest matched-protocol 50 ps/window reconstruction places the sampled
relay PMF maximum at 25.910 kcal/mol, s = 0.6875. Its 738 configurations have
Kish weight ESS 362.15; the conditional pointwise 95% interval is
25.286–26.495 kcal/mol. However, early/late trajectory-half maxima differ
by 2.087 kcal/mol, so a converged activation free energy is not established.
The detailed 45 ps structural audit identifies comparatively stable local
geometry near the maximum in delivery windows D007–D010, suitable for
exploratory TS-like structural selection rather than a verified equilibrium
transition-state ensemble.

The early PMF features combine hard-corner projection and poorly supported
configurations outside the original center line. A separate late-activation
rearrangement changes HG1–leaving-N distances by 1.53–1.62 Å in A026–A028
while HG1 stays associated with Nα. These observations motivated the running
33-state activation supplement and six running independent-start controls;
they do not imply that the corrected sampling has already converged. Original
and revised analyses remain identifiable. Path provenance, quantitative
support/drift tables, corrective protocols and unresolved acceptance criteria
are consolidated in [SI S1–S8](SUPPORTING_INFORMATION_DRAFT.md); the dated
entries below preserve earlier checkpoints.

The 50 ps feature audit distinguishes a shoulder at s ≈ 0.4 from a shallow
maximum at s = 0.5375 followed by a minimum at s = 0.5875. Their 1.086 kcal/mol
difference persists in paired within-history bootstrap estimates (conditional
95% interval 0.867–1.259 kcal/mol using 5 ps blocks) and both temporal halves.
Nevertheless, its strong dependence on projection geometry, including 37.4%
vertex-associated weight in the trough region of the frozen-45 ps audit,
precludes assignment as a distinct chemical barrier or metastable TI1 basin.
The shared TI1-like PES reference maps to s = 0.537776, rather than the
s ≈ 0.4 shoulder. The early/late primary maxima remain at the same s = 0.6875;
their 2.087 kcal/mol difference describes barrier-height drift. Detailed
definitions, paired contrasts, geometry and caveats are in SI S1 and S9.

## Reassessment of direct-route TS connectivity (2026-11-23)

Inspection of the installed Amber DFTB implementation showed that 70-cycle
inner SCC/Broyden trial failures can recover within the overall SCF budget.
Our previous log gate had rejected these recovered trials. Corrected,
source-validated history parsing identified five/nine recovered trials in the
two saved downhill branches, without unrecovered errors or temperature changes.
Fresh 0 K native gradients independently accepted both endpoints, with maximum
forces 9.38e-6 and 9.51e-6 Eh/bohr. The minus branch is E-S (OG1-C54=3.123 A,
OG1-HG1=0.981 A, C54-N59=1.360 A); the plus branch is acylenzyme
(OG1-C54=1.329 A, HG1-N59=1.019 A, C54-N59=3.062 A).
The candidate-to-relaxed-E-S potential-energy difference is 46.41 kcal/mol,
and the acylenzyme is 2.71 kcal/mol above this E-S minimum under the same
frozen-state Hamiltonian. These values are not a validated activation free
energy or evidence for a viable catalytic route.

Three independent evaluations at the candidate produced identical gradients;
its maximum force 9.24e-5 Eh/bohr meets the original 1e-4 criterion. First-order
saddle certification remains incomplete: the symmetrized Hessian has one
negative eigenvalue, but the conservative uncertainty screen leaves soft-mode
signs unresolved. The endpoint results establish diagnostic mode-directed
connectivity, not a formal IRC. Original data and prior false-negative gates
are preserved alongside the corrected analysis.

## Matched sequence-mask structural pilot (2026-11-22)

A matched pilot compared four selected sequences from a 19-position mask and
four from a nested 29-position mask, alongside WT, K59D and V111C. Each
sequence was predicted with five seeds and four PA6 L4 ligands per tetramer.
All 55 model-seed endpoints reached the Amber minimization force tolerance;
52 were newly computed and three qualified WT controls were reused. Two
previous WT seeds were regenerated to match the Violet prediction runtime.

| Cohort | Tier A/B sites | Native-Thr sites | Joint-pass sites | Model seeds with ≥1 joint pass |
| --- | --- | --- | --- | --- |
| WT | 10/20 | 5/20 | 1/20 | 1/5 |
| Focused 19-position mask | 24/80 | 21/80 | 8/80 | 4/20 |
| Broader 29-position mask | 20/80 | 43/80 | 12/80 | 7/20 |
| K59D control | 10/20 | 6/20 | 0/20 | 0/5 |
| V111C control | 10/20 | 16/20 | 7/20 | 3/5 |

Joint pass denotes Tier A/B catalytic geometry together with the native-Thr233
conformation gate. The broader arm retained native-like Thr conformations more
often but did not improve Tier A/B-only occupancy uniformly. Retaining only
negative signed Herschlag phi yielded 11/80, 3/80 and 0/20 joint-pass sites
for broader, focused and WT, respectively. Positive-phi models remain separate
local binding-pose hypotheses. Broader mask_07 provided six joint-pass sites
across three of five seeds, all negative phi; focused mask_03 provided three
across two seeds. The four active sites within a model and the five seeds
within a sequence are nested observations, not independent activity assays.
The small pilot establishes neither statistical significance nor improved
chemical barriers or polymer turnover. K59D's zero joint passes despite
activity in noisy lysate/MS assays underscores the limited sensitivity of
these structural gates as activity classifiers. No activity-fitted cutoffs
were introduced. Source tables, acceptance records and scripts are under
`design/nyl12_ligandmpnn_pilot/ensemble_mask_comparison/validation/analysis/`.

In canonical full-precursor numbering, mask_03 carries S50A, V51A, S153A,
A187T, V188I and L271F (beta local L39F); mask_07 carries S50A, V51A,
A92K, N97D, S153T, A187T and V188T. The shared exact substitutions are
S50A, V51A and A187T. All declared hard-protected sites remain unchanged;
candidate, generation and relaxed-chain sequence checks are documented in
`design/nyl12_ligandmpnn_pilot/ensemble_mask_comparison/md_followup/sequence_comparison.json`.
For the flipped-only follow-up WT seed 04 has four negative-phi Tier A sites,
but none passes the native-Thr gate. This does not invalidate WT as a control;
it limits direct attribution of differences to sequence. Positive-phi results
above remain separate observations, not evidence of a forbidden binding mode.
Across five WT relaxed endpoints, Nα–leaving-N distances averaged 4.65 Å
(4.24–5.47 Å; 16 negative-phi sites) versus 3.61 Å (3.51–3.67 Å; four
positive-phi sites). Sites are nested within models. These data do not support
an automatic proximity advantage for the flipped pose; direct transfer would
require rearrangement, with water mediation another hypothesis. The shorter
positive-phi distances alone do not establish a relay mechanism either.

## Exploratory E–S sequence-design pilot (2026-11-22)

WT and eight designed sequences were modeled with four bound PA6 L4 molecules
and five prediction seeds each (45 tetramers). All minimization processes
completed; 44 achieved the common force tolerance. Raw predictions yielded
no Tier A/B sites. After relaxation, 76/180 assigned sites met Tier A/B, and
40/180 also passed the native Thr233 conformation gate. Excluding the single
unconverged model gave 38/176 joint-passing sites across 20 model seeds. WT
had three joint sites across two of five models; designed variants 03/04 each
had seven across four models, and variant 06 had eight across three models.
All four sites are nested within a model; the small ensemble and mixed original
prediction-host builds preclude a validated activity ranking. These E–S
geometry results motivate a controlled broader-mask comparison and matched
known-active controls, not a claim of transition-state stabilization or
improved catalysis. All models, failed gates and the unconverged case were retained.

# Results — working draft

## Leaving-group relay candidates — exploratory screen, 2026-11-21

Screening sixteen 100 ns WT trajectories and neighboring saved frames identified
one unique assisted configuration with all directional hydrogen-bond legs and
Tier B catalytic geometry: matched NH2/ASP272/ASP274 replica 03, frame 9386,
with Lys156–water29282–water4517–leaving-amide-N connectivity. Its d1/d2/d3
were 3.287/3.815/2.865 Å, attack angle 86.69° and signed phi +74.06°. However,
Thr OG1 and Nalpha displacements from the reference were 2.396 and 2.958 Å,
outside the current native-conformation criteria. This is a structural donor
network, not evidence that Lys acts as the catalytic acid.

An ASH272 replica 1, frame 7316 nearpass contained an OG1–water9397–leaving-N
network with Tier A geometry and terminal H–N distance 2.50964 Å, only 0.00964 Å
above the screening cutoff. It also failed native Thr displacement/psi criteria.
No frame among the twenty bounded native-audit selections passed all native
criteria. Three unchanged diagnostic restarts were retained; no accepted new
QM/MM seed or mechanism was assigned. These results do not exclude other
frames, water reorganization, or productive conformations outside the sampled
ensembles. Known direct-route controls were not counted as new assisted relays.

## Preliminary NEB-seeded umbrella sampling (2026-11-21)

**Closeout, 2026-11-22.** All 63 windows completed six accepted 5 ps
production blocks (30 ps/window; 1.89 ns aggregate). Using the same native
two-coordinate bias model, histogram grid and fixed E–S density-reference bin,
the updated marginal PMF maximum was 47.05 kcal/mol (previously 46.94).
All 50 within-window 5 ps block-bootstrap refits retained connected overlap;
the pointwise interval at the maximum bin was 45.41–47.87 kcal/mol. The
unbiased-target effective sample size remained only 7.29, and windows 028,
030 and 032 retained block-drift flags. This interval does not account for
unresolved slow-state sampling or Hamiltonian error. We therefore do not
interpret the profile maximum as a converged activation free energy. Further
sampling of this direct-route hypothesis was discontinued because of its
persistently unfavorable preliminary profile and low expected value relative
to testing alternative pathways. All trajectories, restarts and analyses were
retained; this decision does not establish that alternative mechanisms are
inaccessible or that the enzyme cannot catalyze PA6 hydrolysis.

An exploratory 300 K DFTB3/MM umbrella campaign seeded from the converged
regular direct-acylation NEB contained 1,190 ps of accepted production across
all 63 windows (10–30 ps/window) at this checkpoint. Connected sampled
overlap permitted a preliminary MBAR marginal along q_acyl = d(C,N_leaving)
− d(C,OG1). Its maximum was 46.50 kcal/mol relative to a fixed E–S
free-energy-density bin; the pointwise 95% within-window block-bootstrap
interval at that fixed maximum bin was 44.54–47.56 kcal/mol. This is not a
validated activation free energy: pooled target ESS was 28.28, three windows
showed block drift, and independent-start/hysteresis and slow-branch sampling
were not established. The 0 K source NEB maximum was 35.80895 kcal/mol;
these different reference definitions do not isolate an entropic correction.

HG1 was nearest Thr233 N-terminal N in 2,491 of 23,800 raw biased frames,
principally windows 028–034, rather than nearest the intended leaving N.
Those counts are not equilibrium populations. The alternative branch closely
tracked both distance-difference umbrellas: for example, window 031 had
mean q_H = 0.4417 Å versus target 0.4568 Å while mean HG1–leaving-N was
1.9161 Å. Thus the present CVs do not uniquely resolve the proton-transfer
route; merely increasing their force constants would not remove configurations
with the same CV values. All frames were retained. Sampling was ongoing at that checkpoint and
was closed after 30 ps/window, as reported above. The high projected maximum does not presently support a viable
direct-acylation mechanism. Frozen figures, tables, limitations and hashes are
in [the preliminary record](../docs/neb_us_preliminary_findings_20261121.md).


## Exploration of acylation pathways

We considered a direct concerted acylation route in which Thr233 OG1 attacks
the scissile substrate carbonyl carbon while HG1 transfers to the substrate
amide nitrogen, with cleavage of the scissile C–N bond leading to the
acylenzyme. This route involves a proposed four-membered arrangement of
OG1, HG1, the substrate nitrogen, and the acyl carbon. Coordinate driving
and an E–S-to-acylenzyme NEB calculation were used to explore this hypothesis.
Here, concerted denotes a coupled reaction hypothesis and does not require
synchronous changes in the individual bond distances. These exploratory
calculations have not yet established a validated first-order saddle point.

The original calculations treated Asp272 and Asp274 as deprotonated. The
triad-mediated mechanism and protonation hypothesis proposed for NylC [R25]
motivated a subsequent comparison with Asp272 protonated, Asp274 deprotonated,
and the Thr233 N-terminus neutral. The initial trajectory comparison is
reported below; reaction-path results for this state remain pending.

**Exploratory result, 2026-11-13.** Two 100 ns ASH272/neutral-N replicas
yielded 3,886 and 1,724 Tier A frames among 10,000 frames each. The prior
ASP272/neutral-N replicas yielded 37 and 238 under the existing geometric
screen. The larger ASH272 occupancies suggest greater near-reactive pose
persistence in these starts, but different initial ensembles and only two
replicas per state preclude a causal protonation or rate conclusion. A
one-water Thr233 N–Asp274 OD2 bridge occurred in 11.45% of sampled frames of
ASH replica 1, and an OG1–ASH272 OD1 bridge in 4.0% of ASH replica 2;
occupancy does not prove proton transfer. Four independently selected ASH272
E–S snapshots converged under unrestrained DFTB3/MM optimization and passed
the geometric Tier A filter. The replica-1 Tier A start gave the shortest
OG1–substrate-carbonyl C distance (2.778 Å) with oxyanion-hole distances
2.961 and 2.981 Å, αBD 103.84°, signed Herschlag φ +85.72°, and
CB–OG1–C 113.45°. However, in every optimized endpoint the original
Asp272 HD2 moved to Asp274 OD2 (H–O 1.02–1.05 Å), so none preserves the
nominal ASH272 microstate. This is an observed endpoint proton transfer, not
evidence by itself that Asp274 is protonated during catalysis. The native
scissile amide C–N and Thr233 OG1–HG1 bonds remained intact.

An earlier 16-image direct-route DFTB3/MM NEB stopped at its 500-cycle limit
without force convergence and had a ~70.6 kcal/mol image outlier. A later
25-image trace-seeded, smaller-step calculation converged by the native
optimizer at cycle 477. Among its 24 regular images, the maximum was
35.80895 kcal/mol relative to image 1 (image 8). Reactive-coordinate and
endpoint-identity checks passed, whereas a complete nonbonded-clash screen
and first-order saddle verification remain outstanding. The ~46.36 kcal/mol
direct dimer candidate was referenced to a separately minimized E–S
structure and is not the same observable or necessarily the same geometry;
these numbers cannot be interpreted as a measured barrier reduction. A
bounded ±0.05 Å finite-difference probe found energy and force directional
curvatures within 0.73%, but the global low-mode eigensolver failed to
converge eigenpairs within 800 Hessian-vector products. No transition state
is yet verified.

## Protonation-state interpretation and testable hypotheses

The ASH272 MD replicas had many more geometrically Tier A frames than the
earlier ASP272 replicas, but those trajectories imposed the ASH272 protonation
through their fixed-charge topology. The comparison also began from different
initial ensembles. Thus the occupancy difference supports a **testable
pose-stabilization effect of the chosen microstate**, not an experimental
assignment of the catalytic proton. The NylC crystal-panel Asp–Asp oxygen
distances below likewise do not establish Asp306–COOH. In all four subsequent
unrestrained Nyl12 QM/MM E–S optimizations, the proton initially on Asp272
localized on Asp274. This suggests that, for those four structures and that
Hamiltonian, Asp274–COOH is favored over the prepared Asp272–COOH local
minimum. It does not determine equilibrium populations in solution or during
turnover, where solvent, pH, temperature, and protein motion matter.

Three bounded hypotheses follow. First, a proton on either member of the
Asp272/Asp274 pair may improve binding geometry relative to two carboxylates,
independent of which Asp carries it. This can be tested with matched 300 K MD
replicas initialized from the same E–S pose for ASP/ASP, ASH272/ASP274, and
ASP272/ASH274, with identical sampling and Tier filters. Second, the proton
may exchange within the pair as the active site reorganizes; QM/MM
proton-transfer scans or enhanced sampling on matched snapshots can test
that without assuming the original ASH272 assignment. Third, the apparent
QM/MM transfer could reflect DFTB3, embedding, or a specific starting pose;
sparse higher-level QM/MM single-point/gradient comparisons on the *same
geometries* and independent E–S seeds can test its robustness. A classical
ASP272/ASH274 comparison needs a verified topology, proton placement, total
charge, and counterion inventory.

## Bounded water-assisted activation scan (2026-11-17)

Starting from the force-converged Tier A ASP272/ASH274 E–S model with a
neutral Thr233 N terminus, we tested a water-assisted activation branch using
a 102-real-atom DFTB3/MM subsystem containing WAT1576. The 25 restrained
optimization windows coupled a composite two-proton relay coordinate to an
independently restrained OG1–substrate-carbonyl distance. Each window reached
the engine force-convergence criteria. At the endpoint, Thr HG1 was bound to
the relay water (O–HG1 1.015 Å), and the water's original H2 was bound to
Asp272 (OD1–H2 0.985 Å). Asp274 retained its proton; the Thr N terminus
remained neutral. Thus this branch protonated Asp272 rather than the Thr
N terminus and left both Asp side chains neutral.

The endpoint did not satisfy the predefined tetrahedral-geometry gate:
OG1–carbonyl C was 1.852 Å versus a target of 1.650 Å, with carbonyl C–O
1.300 Å and scissile C–N 1.416 Å. The physical QM/MM potential energy rose
monotonically to +54.02 kcal/mol relative to the accepted E–S seed; including
the remaining 4.13 kcal/mol restraint energy gives +58.15 kcal/mol. These
values describe a restrained PES scan, not an activation free energy or a
converged saddle-point barrier. The conditional unbiased endpoint release
was not launched because the geometric gate failed. The result disfavors
this sampled branch but does not establish that TI1 is absent under another
protonation pattern, reaction-coordinate timing, protein conformation, or
Hamiltonian. In particular, it does not directly test the proposed
Thr-NH3+/oxyanion tetrahedral state.

Across the calculations examined so far we have not established a stable TI1
or a verified first-order acylation saddle. Earlier TI1-like releases reverted
toward E–S under their respective setups; those negative results and this
incomplete scan are not equivalent tests of the same chemical state. A
tetrahedral geometry may also lie on a concerted addition–elimination pathway
without forming a persistent minimum. The next discriminating test is a
bounded two-coordinate activation/attack map on one accepted E–S model,
followed by unbiased release and sparse matched-embedding method checks.

Evidence: `qmmm/pa6_flipped_model30/07_ash274_comparison/07_water_to_asp272_ti1_like/`
(`window_025/acceptance.json`, `protocol.json`, `energy_ledger.csv`). No new
PMF, validated TS, or intermediate-stability claim follows from this scan.

## Independent activation/attack grid: completed diagnostic (2026-11-18)

All 25 reported restrained grid points completed. No point passed the
declared tetrahedral-intermediate geometry gate. The terminal attack points
in the four rows retaining the intended proton inventory had OG1–C distances
of 1.887, 1.886, 1.860 and 1.783 Å, with physical potential energies
+28.34, +32.71, +36.62 and +54.58 kcal/mol relative to the common E–S seed.
Attack remained uphill in each row and lagged its nominal 1.50 Å target.
This incomplete coverage of actual reaction coordinates prevents a conclusion
that TI1 is absent from the full potential-energy surface.

The highest nominal q_N row followed an atom-label exchange branch. At its
first grid point, Thr HG1 was bound to water O (0.986 Å), while water H1
was bound to Thr OG1 (0.980 Å); the Thr N terminus remained neutral.
Thus the −4.54 kcal/mol energy of this point describes a reorganized
reactant geometry, not a proton-activated intermediate. The signed distance
difference of a single labelled hydrogen did not distinguish exchange with
solvent from chemical activation. Subsequent reaction-coordinate design must
monitor proton occupancy of both donor and acceptor, allowing exchange of
chemically equivalent protons. Sparse selected-state method comparisons are
still in progress; no new barrier or unbiased intermediate is established.

Evidence: `08_activation_attack_grid/grid_points.json` and each point's
`acceptance.json`, under the model30 ASH274 comparison tree. Hydrogen
destinations were checked against the nearest full-system heavy atoms for
the first and last points in row 5, rather than inferred from q_N alone.

## Unbiased activation release and proton-occupancy audit (2026-11-18)

We audited all 25 grid points using the 54 real QM hydrogen atoms, excluding
fictitious link atoms, and retained each hydrogen's nearest heavy-atom
partners and declared ambiguity thresholds. The audit confirmed that the
highest labelled-hydrogen coordinate row exchanged Thr HG1 with water H1;
it did not produce the intended persistent proton-activated species.

A separate unbiased DFTB3/MM minimization from q_004_attack_001, whose HG1
was initially nearer Thr N, reached force/SCC convergence. The same proton
exchange occurred: HG1 bound water O at 0.985 Å and water H1 bound OG1 at
0.980 Å. A full real-QM hydrogen audit found two protons on Thr N and one
on OG1, consistent with E–S chemistry. OG1–substrate C was 3.205 Å. This
endpoint was 4.7757 kcal/mol below the original E–S reference and retained
Tier B geometry (d2/d3 3.103/2.968 Å; attack angle 117.39°; signed phi
+102.52°). These results identify a relaxed alternative reactant endpoint,
not a stable proton-activated intermediate or TI1. Its lower potential energy
does not establish global conformational or sampling convergence.

The smooth, label-independent N–H minus OG1–H coordination coordinate
reproduced the independently audited values at every point. A native
Sander/PMD integration test nevertheless applied none of its intended
0.20 kcal/mol occupancy bias during the tested DL-FIND minimization. Native
CV input files alone are therefore insufficient for the next optimization
campaign. The analytic coordinate implementation was tested independently;
no occupancy-driven reaction path was launched using the inactive hook.

Evidence: `08_activation_attack_grid/proton_occupancy_audit/`,
`diagnostic_activation_release/scientific_assessment.json`, and
`occupancy_coordinate_preflight/attempt_2/scientific_acceptance_corrected.json`.

## Saved-gradient diagnosis and verified occupancy callback (2026-11-18)

Saved DFT and GFN2-xTB gradients showed local resistance to nucleophilic
attack in all three tested geometries. The table reports derivatives with
respect to increasing OG1–C distance while holding q_occ fixed; a negative
value means shortening the distance is locally uphill.

| Geometry | ωB97X-D/def2-SVP | GFN2-xTB |
| --- | ---: | ---: |
| E–S | −10.49 | −9.51 |
| Partially activated (q_004_attack_001) | −17.78 | −19.41 |
| Attack (q_003_attack_005) | −59.59 | −55.26 |

Units are kcal/mol/Å for the matched fixed-point-charge **embedded-QM**
component. The corresponding q_occ slopes (kcal/mol per coordination unit)
were +1.95/−0.51, −0.98/+4.12 and +9.98/+5.64 for DFT/xTB, respectively.
Thus xTB reproduced attack resistance but disagreed in sign on two small
proton-transfer derivatives. These three local comparisons do not validate
xTB globally or establish the absence of TI1. Native DFTB3 total QM/MM
derivatives are retained separately; their raw magnitudes are not directly
comparable to this embedded-QM-only table. No new QM calculations were needed.

The replacement analytic callback passed a real optimizer integration proof:
the prescribed initial 0.20 kcal/mol bias and its nonzero analytic force were
present, and input geometry, energy units and force composition passed their
explicit gates. Four native calls supported two deliberately bounded optimizer
iterations; this was a coupling test, not evidence of molecular convergence.
A four-point occupancy/attack pilot was then launched, with process, force
and chemical-state acceptance recorded separately. It has not yet established
a new intermediate, reaction barrier or PMF.

Evidence: `08_activation_attack_grid/reference_checks/gradient_analysis/`
and `occupancy_callback_pilot/callback_proof/scientific_acceptance.json`.

The first pilot point stopped at 158 accepted optimizer iterations before
force convergence (maximum component 0.277869 versus 0.12 kcal/mol/Å).
The final trial displacement was only 4.77×10⁻⁹ Å, yet the total energy changed
by −0.0010040 kcal/mol rather than the +3.10×10⁻⁸ kcal/mol predicted from
the analytic gradients. One ordinary MM pair, GLU754 OE2–GLN757 O (topology
atoms 11272/11330), crossed the 10 Å cutoff. Its calculated screened-Coulomb
plus Lennard–Jones removal energy was −0.0009792 kcal/mol; the difference
from the observed jump was below native energy print resolution. Predicted
and observed equal/opposite gradient jumps likewise agreed within force print
resolution. Real-QM cutoff membership was unchanged. This numerical
discontinuity explains failure of the smooth-energy line search; it does not
indicate a chemical barrier or electronic convergence failure. A gradient-based
DL-FIND continuation was launched without changing the potential or force gate.
Evidence is retained in `occupancy_callback_pilot/line_search_diagnosis/`.
With the gradient-based continuation, A met the unchanged force criterion
after three additional steps (maximum component 0.109355 kcal/mol/Å), and
the next attack point started. The force-converged biased A geometry retained
three N-terminal protons, no covalent proton on OG1, intact water and the
ASH274 proton. This verifies the numerical repair, not an unbiased activated
minimum or a stable tetrahedral intermediate.

## Completed occupancy-controlled attack pilot (2026-11-18)

All four points met the declared maximum biased-gradient criterion. The
intended net proton inventory persisted: Thr N carried three protons, OG1
none, water two and ASH274 one. The only real-QM hydrogen ownership change
relative to original E–S was transfer of HG1 from OG1 to Thr N. The smooth
coordinate therefore avoided the previous proton-label exchange artifact.

| Point | OG1–C (Å) | Substrate C–O (Å) | Substrate C–N (Å) | Physical ΔE vs E–S (kcal/mol) |
| --- | ---: | ---: | ---: | ---: |
| A | 3.1403 | 1.2696 | 1.3508 | 17.052 |
| B | 2.6623 | 1.2689 | 1.3551 | 20.633 |
| C | 2.2266 | 1.2699 | 1.3734 | 28.416 |
| D | 1.8537 | 1.2919 | 1.4090 | 42.763 |

At D, the carbonyl's out-of-original-neighbor-plane height increased to
0.2783 Å from 0.0098 Å in E–S, with angle sum 348.57° and Bürgi–Dunitz
angle 108.24°. These descriptors show attack-like pyramidalization, but D
did not meet the established attack ≤1.75 Å and C–O ≥1.30 Å TI1 screens.
Its bias energy was 6.630 kcal/mol. These restrained diagnostic points do
not establish a potential-energy barrier, free-energy barrier or stable TI1.

The substrate oxygen lost the Phe113 backbone N contact (3.161→4.110 Å),
while the Asn186 ND2 contact remained short (2.837 Å versus 2.915 Å in E–S).
Loss of one oxyanion-hole contact is a testable contributor to unfavorable
attack geometry/energy; it does not by itself identify the cause or quantify
its energetic contribution. One unbiased D release and a matched sparse
electronic-gradient comparison were initiated to discriminate persistence
and local method sensitivity. Their completed outcomes are given below.

Evidence: `occupancy_callback_pilot/endpoint_audit/` and each final point's
`scientific_acceptance.json` and accepted-iteration ledger.

## Completed D release and limits of a TI1-centered interpretation

Removing both driving biases from D yielded a force-converged E–S geometry
after 249 accepted steps/250 native evaluations. OG1–C returned to 3.211 Å,
C–O to 1.264 Å and C–N to 1.356 Å. Thr N retained only H1/H2, original HG1
bound water O, and water H1 bound OG1. Water remained H2O and ASH274 retained
its proton. This is an explicit negative persistence result for the selected
attack geometry; it does not establish that all TI1 basins or productive
hydrolysis paths are absent. D itself had not met the covalent/tetrahedral
geometry screens before release, so its return is also compatible with release
from the reactant side of a later reaction barrier.

The completed finite-embedding electronic checks at the exact D geometry
showed that both ωB97X-D/def2-SVP and GFN2-xTB oppose additional attack at
fixed q_occ: dE/dr_OG1-C = −31.80 and −26.81 kcal/mol/Å, respectively.
Their q_occ derivatives were +8.55 and +7.81 kcal/mol per coordination unit.
These matched electronic-component trends do not support attributing the
current difficulty solely to DFTB3, but do not validate its total periodic
QM/MM surface. Shortening the Phe113 contact at fixed q_occ and attack also
has a positive local electronic derivative (+10.91/+17.05 kcal/mol/Å of
shortening); isolated restoration of this contact is not demonstrated to
rescue the geometry. These are directional derivatives, not hydrogen-bond
energies or barriers, and exclude some mechanical contributions.

The diagnostic pilot varied attack while favoring retained protonation of
Thr N. It did not independently explore cleavage of the substrate C–N bond
and proton delivery to its nitrogen. In the usual N-terminal base/acid cycle,
net transfer of a proton onward from NH3+ to the leaving group would reduce
Thr-N proton occupancy; a fixed high q_occ penalizes that branch unless a
different proton simultaneously replenishes it. Thus the pilot tests one
activation/attack branch, rather than the complete acylation mechanism.
The return to E–S does not distinguish a stepwise route with an unsampled TI1
from a coupled acylation route without a stable TI1. Literature precedent
[R48] supports treating these as alternatives, rather than imposing a minimum
as a prerequisite for productive chemistry.

Primary artifacts: `pilot/point_D/unbiased_release/release_assessment.json`,
`process.json`, and `d_reference/{results.json,gradient_projections.json}` under
the occupancy callback pilot. Full stationary-point classification by Hessian
has not been performed; no new catalytic barrier is claimed.

A separate coordinate audit clarifies the leaving-group problem. The distance
between Thr Nalpha and the substrate leaving N is 5.80 Å in original E–S,
5.23 Å at D and 5.88 Å after release. The closest Nalpha-bound proton remains
4.49 Å from the leaving N at D. Direct Nalpha proton donation is therefore
not arranged in these selected structures. At D the QM water is closer
(O–N 3.35 Å; nearest owned H–N 2.60 Å), whereas the ASH274 proton is 8.19 Å
away. These distances motivate testing a reorganized proton relay and nitrogen
orientation; they do not establish that such a relay is energetically viable.
The audit is in `analysis/nyl12_mechanism_evidence_20261118/acid_reach.json`.
It reinforces that attack geometry alone does not specify a complete chemical
pathway for amide cleavage.

## Existing-MD screen for leaving-group proton delivery (2026-11-18)

A bounded search of the six existing 100 ns, neutral-Thr-NH2 E–S replicas
at 10 ps/frame found no preorganized one-water Nalpha→water→leaving-amide-N
bridge under the unchanged structural gates. Of 60,000 frames, 18,958 passed
Tier A/B geometry with positive signed Herschlag φ, but only 51 also passed
the native-Thr and intact-PA6 gates. The primary ASP272/ASH274 replicas
contributed eight and zero such frames; the ASP272/ASP274 controls contributed
zero and 31, and the ASH272/ASP274 controls 12 and zero. All 51 lacked even
the required ≤3.5 Å water-O contact to both nitrogens; therefore none reached
the leaving-leg or strict two-leg hydrogen-bond classes. The six-case table
and exact unchanged thresholds are in the executed Methods section below.

Native displacement, rather than Tier geometry alone, was the main filter.
In primary replica 1, OG1 displacement exceeded 0.75 Å in 5,851/5,865
Tier A/B positive-φ frames and Nalpha displacement exceeded 1.25 Å in
5,747/5,865 (overlapping failures); their median displacements were 2.03
and 2.35 Å. In the eight fully eligible primary frames, Nalpha–Nleave
was 4.06–4.56 Å. The water minimizing the larger of its two N–O distances
was WAT22725 in frame 93: Nalpha–O 7.09 Å, O–Nleave 4.99 Å, and its best
owned H–Nleave contact 5.14 Å at 76.1°. No starting restart was selected.

This negative result concerns preorganization in the sampled fixed-charge
E–S ensembles for mature-substrate hydrolysis. It does not exclude transient
water reorganization, multiple-water networks or other conformations, and
does not test enzyme maturation/autocleavage. Neither ensemble-averaged
acidity nor a catalytic free-energy barrier is inferred. Authoritative
counts and primary nearpasses are in `00_screen/bounded_screen_acceptance.json`
and `00_screen/diagnostics_attempt1/diagnostics.json` under
`qmmm/pa6_flipped_model30/07_ash274_comparison/09_water_relay_acylation/`.

## NEB numerical-spacing diagnostics — provisional (2026-11-19)

The ASP272/ASH274 acyl-path NEB showed repeated native kink repairs after
optimizer step capping. Reset-associated physical maxima increased
35.08→82.74 kcal/mol (cycles 244→245) and 32.83→75.15 (269→270), interrupting
local relaxation. Thus a low instantaneous maximum does not establish sustained
progress. Four matched-source numerical trials now compare uniform 24/48-image
and adaptive 24-image L-BFGS bands, with a short 24-image CG diagnostic. All four
movies have published; native and comparison monitors remain active. Their
early profiles are initialization diagnostics: neither improved convergence
nor a validated barrier, transition state or kinetic mechanism is established.
Force reduction, resets, coherent chemical continuity and actual work remain
the comparison criteria. The retained source is cycle 268; exact protocols
and seed/startup exceptions are documented in Methods and the spacing-test
README. These numerical seed reviews do not certify chemical stationarity.

## Barrier scale and kinetic interpretation

The assay used 75 °C (348.15 K) for 6 h, whereas the present MD used about
300 K. With transition-state theory, `k = κ(k_B T/h)exp(−ΔG‡/RT)`; setting
the transmission factor κ to one gives illustrative single-step rates at
348.15 K of about 0.11 s⁻¹ for ΔG‡ = 22 kcal/mol, 0.0062 s⁻¹ for
24 kcal/mol, 0.00035 s⁻¹ for 26 kcal/mol, and 1.1×10⁻⁶ s⁻¹ for
30 kcal/mol. Roughly 22–26 kcal/mol is therefore an initial plausibility
range for a bound chemical step on the assay timescale, **not an acceptance
cutoff**. Crude-lysate conversion of polymer powder also depends on active
enzyme concentration, substrate accessibility and binding, competing steps,
and product release. A NEB potential-energy maximum is not ΔG‡ and cannot
be inserted into this rate expression. A converged PMF at assay temperature,
with an appropriate reactant-state reference, would offer a more relevant
comparison. This calculation has not yet been done.

## Asp–Asp geometry across the NylC crystal panel

Across the nine Table 1 entries of Negoro et al. (2023), we measured 31
deposited sites, including mature enzymes, uncleaved precursors and a
chemically cleaved Cys267 variant. The smallest Asp306/Asp308 oxygen-pair
distance at each site ranged from 3.5794 Å (5XYO chain B) to 4.1736 Å
(7YU2 chain A). None was below 3.5 Å. Thus the deposited panel does not
provide a short Asp–Asp oxygen contact that independently establishes a
proton-shared carboxyl pair. These distances do not determine protonation,
exclude substrate-induced rearrangement, or invalidate an acid–base mechanism.

| PDB | Enzyme/variant | State | Deposited sites | Site-minimum O–O range (Å) |
| --- | --- | --- | ---: | ---: |
| 5XYG | NylCp2 wild type | Mature | 2 | 4.0985–4.1535 |
| 3AXG | NylCA wild type | Mature | 15 | 3.8092–4.0669 |
| 5XYO | NylCp2 D122G | Mature | 2 | 3.5794–3.8284 |
| 5XYT | NylCp2 H130Y | Mature | 2 | 3.8701–4.0311 |
| 5Y0L | NylCp2 D122G/H130Y | Mature | 2 | 3.8618–3.9588 |
| 5Y0M | NylCp2 D122G/H130Y/D36A/E263Q | Mature | 2 | 3.9110–3.9163 |
| 7YU0 | NylCp2 H130Y/N266A/T267A | Precursor | 2 | 4.1220–4.1417 |
| 7YU1 | NylCp2 D122G/H130Y/T267C | Precursor | 2 | 3.9752–4.0344 |
| 7YU2 | NylCp2 D122G/H130Y/T267C | Hydroxylamine-cleaved | 2 | 4.0995–4.1736 |

The 3AXG count refers to 15 deposited chains with complete target oxygen
pairs; additional nominal or symmetry-related sites were not imputed.
The mature Fig. 10 reference, 5Y0M, gave minima of 3.9163 and 3.9110 Å
in its two independent sites. Consequently, the mechanistic proposal that
Asp306 becomes protonated should be treated as circumstantial support for
testing explicit microstates, rather than a protonation assignment measured
from this crystal panel. NylC Tyr146 maps to Nyl12 Phe113, while Lys189,
Asn219, Thr267, Asp306 and Asp308 map to Lys156, Asn186, Thr233, Asp272
and Asp274, respectively. The Tyr phenolic OH mechanism therefore cannot be
transferred unchanged to the actual Nyl12 sequence.

Negoro et al. reported that H-GYAQ K189A retained only 0.032 U mg⁻¹
cleavage-normalized activity on Ahx cyclic oligomer (~0.6% of parental enzyme),
but its processing reached only 33% after further incubation [R25, Table 1,
Fig. 8D; Fig. S12]. The normalization addresses the incomplete cleavage, yet
the mutation's activity effect does not by itself identify a specific proton
transfer or substrate-contact role. Lys156 protection in Nyl12 is therefore a
precaution based on this structural analogy; no direct Nyl12 K156-mutant
evidence establishes that the same function is required there.

## Static pKa sensitivity: cleavage state and Asp-pair hypotheses

The corrected NylC predictions are summarized below. Ranges span resolved
chains, not statistical confidence intervals. Values are model predictions;
none constitutes an experimentally determined protonation assignment.

| NylC input | PROPKA output | Asp306 pKa | Asp308 pKa | Thr267 free N-terminal pKa |
|---|---|---:|---:|---:|
| Mature 5XYG, corrected termini | Default | 2.19–2.21 | 5.49–6.49 | 6.35–6.55 |
| Mature 5XYG, corrected termini | Coupled alternative | 2.19–2.21 | 7.24–8.45 | 4.59–4.60 |
| Uncleaved 7YU0 | Default | 4.92–6.34 | 4.18–6.37 | Not a free terminus |
| Uncleaved 7YU0 | Coupled alternative | 4.99–6.22 | 5.07–5.53 | Not a free terminus |
| Uncleaved 7YU1 | Default | 6.36–6.39 | 4.24–6.53 | Not a free terminus |
| Uncleaved 7YU1 | Coupled alternative | 5.01–6.39 | 5.59–6.53 | Not a free terminus |

The precursor structures were not back-mutated. Differences therefore combine
cleavage state, mutations and structural environment; they cannot be attributed
to maturation alone. The corrected mature predictions do not favor specifically
protonated Asp306. The coupled alternative instead permits an elevated Asp308
pKa. Its correspondence to Nyl12 Asp274 motivates a competing microstate test,
not a transferred protonation assignment. Likewise, a relatively low mature
NylC terminal pKa is consistent with testing a neutral N-terminal base but
does not establish the corresponding Nyl12 state.

For the substrate-facing Nyl12 beta site E, the original default predictions
were:

| MD starting geometry | Asp272 pKa | Asp274 pKa | Thr233 free N-terminal pKa |
|---|---:|---:|---:|
| ASP272/ASP274 replica 2, frame 284 | 1.02 | 3.44 | 9.70 |
| ASH272/ASP274 replica 1, frame 4868 | 0.88 | 6.95 | 8.93 |
| ASP272/ASH274 replica 1, frame 3492 | 2.37 | 5.84 | 9.62 |

Across all four sites in these three snapshots, Asp272 spans 0.88–6.67,
Asp274 0.83–7.98 and the Thr233 amino terminus 6.53–9.87. Thus neither
specifically protonated Asp272 nor a universally neutral Nyl12 Thr233 amino
terminus is established. The site-E terminal estimates tend toward NH3+ near
pH 8 in an isolated-site interpretation, contrasting with mature NylC. Missing
substrate, conformational sampling, group coupling, crystal mutations and the
uncertain assay-temperature pH limit that comparison. No fixed protonation
assignment was changed automatically on the basis of these screens.

The MCCE results cannot resolve the uncertainty: mature NylC's apparent
Asp pKas below 0 and terminal pKas above 14 were scientifically rejected
because of artificial internal termini, while complete Nyl12 failed input
preflight before titration. Treating these as a valid independent prediction
disagreeing with PROPKA would be misleading. Current ASH274 MD comparisons
therefore test sensitivity to an explicit hypothesis; increased geometric
occupancy does not establish that microstate's equilibrium population.


## Diagnostic MCCE–PROPKA comparison and nearby-site flags (2026-11-20)

The corrected complete-Nyl12 MCCE pilot finished but did not establish reliable
quantitative catalytic pKas. Most target curves were saturated over pH 0–14.
A single-sigmoid Asp272 fit disagreed with its observed midpoint, and the
native His257-E >14 label contradicted an almost entirely neutral-state curve.
The pinned FTPL proline backbone charges also differed from the bundled legacy
template; this parameter inconsistency has not been shown to explain the
anomaly. These findings limit interpretation independently of native exit status.

Matched PROPKA predicted Thr233 N-terminal pKas 7.06–9.70, Asp272 1.02–1.99,
and Asp274 2.95–4.37 for the HIS-normalized snapshot. Coupled alternatives and
all four site values are retained separately. The protein copies have different
MD conformations, so exact pKa symmetry is not expected. Nearby Lys156 had
PROPKA values 8.46–9.91 versus its model 10.5; His257 4.85–5.22, Tyr267
14.00–14.57 and Asp45 −1.97 to −0.06 were additional shifted groups.
These are hypotheses about electrostatics/proton availability, not established
catalytic roles or a basis for automatic protonation changes. Substrate removal,
the single structural snapshot and method disagreement remain limitations.


## Matched-design MD: two independent replicas (2026-11-24)

All eight WT, focused mask_03, broader mask_07 and V111C production runs
completed 100 ns and passed native completion/final-temperature gates. Each
was analyzed at 1,000 times (100 ps spacing) across four fixed substrate/site
assignments, giving 4,000 site-frame observations per replica. The two velocity
replicas are independent units; sites and time-correlated frames are nested.
Native-Thr similarity is reported separately and does not censor these values.

| Sequence | Replica 1 Tier A / A-or-B (%) | Replica 2 Tier A / A-or-B (%) |
|---|---:|---:|
| WT | 10.3 / 45.7 | 12.6 / 55.8 |
| Broader mask_07 | 30.5 / 69.5 | 17.4 / 46.4 |
| Focused mask_03 | 4.8 / 23.3 | 10.9 / 38.7 |
| V111C | 5.7 / 33.5 | 4.7 / 35.6 |

Mask_07 had more Tier A frames than WT in both replicas, but its broader
A-or-B advantage did not reproduce in replica 2. Conditional Tier A among
A-or-B observations was 43.9/37.5% for mask_07 and 22.5/22.6% for WT.
Focused mask_03 and the known-active V111C control retained these geometries
less often than WT. These results support mask_07 as a structural follow-up,
not a prediction of improved catalysis or justification for experimental
spending by themselves. Only two replicas per sequence were analyzed, starting
poses differ, and none of these nonreactive simulations measures a reaction
barrier. Source-bound tables, first/second-half summaries, native receipts and
plot are retained under `design/nyl12_ligandmpnn_pilot/ensemble_mask_comparison/`
`md_followup/analysis/matched_replica_comparison.{json,csv,md,png}`.


## Native-Thr gate sensitivity and structural interpretation (2026-11-24)

The rare joint native-Thr/Tier A/B passes are dominated by simultaneous
OG1/Nalpha displacement and psi deviations, rather than chi1 rotamer changes.
Among Tier A/B frames, WT versus mask_07 failure rates are 99.89/98.67% for
OG1, 99.84/99.03% for Nalpha, 83.82/90.21% for psi and 5.47/3.71% for chi1.
Modest diagnostic relaxation (1.0 Å OG1, 1.5 Å N, 45-degree psi, 30-degree chi1)
still admits only 2/1829 and 14/2779 frames. The original static WT starts are
borderline OG1 failures (0.757–0.880 Å versus 0.75 Å); the MD distributions
show larger real shifts. Independent alpha- and beta-scaffold fits do not
remove the discrepancy in a bounded WT sample. The original torsion
definitions/circular differences were verified; N-terminal phi is not used.

No numerical thresholds changed. Following the diagnostic audit and PI
approval, native resemblance is retained as a continuous structural diagnostic
and does not reject or rank candidates; it is not a validated activity classifier.
The crystal and ligand-bound MD need not have identical ensembles, and known-active
control rejection already limits hard-filter interpretation. Matched-site
representative and rare closest-native overlays, initial controls, scalar
sensitivity and portable PyMOL scenes are in
`design/nyl12_ligandmpnn_pilot/ensemble_mask_comparison/md_followup/analysis/native_thr_md_gate_audit_20261124/`.


## Retained-product acylenzyme hydration through 51 ps (2026-11-26)

The accepted trajectory now comprises 1 ps heating and 50 ps at 300 K,
including nine 5 ps continuation segments. All segments passed recorded
native/SCC, finite-state, frozen-boundary and acyl-retention checks. No saved
frame satisfied both near-attack annotations (water-O–acyl-C ≤3.5 Å and
water-O–C–carbonyl-O angle 95–125°). WAT23286 approached closest at 30 ps:
4.939 Å and 72.1°. The final nearest separation was 6.314 Å, angle 34.9°.
Thus an initially closer water did not progress monotonically toward attack.
This observation does not establish a water-entry barrier or preclude slower
hydration with the amine product retained.

At the 51 ps endpoint, the Thr233 N-terminus retained H1 and H2 at 1.031 and
1.059 Å; product N retained HG1 and HN at 1.013 and 1.042 Å. Both groups are
neutral NH2. The old water-analysis note describing protonated Nalpha was a
text annotation error, not a change to the native proton inventory. A bounded
extension to 101 ps total is approved; water remains MM until a suitable
hydrated QM/MM starting state is selected. No deacylation barrier is reported.
Source-bound audit: `analysis/deacylation_status_20261126.json`.

## Initial retained-product acylenzyme hydration screen (2026-11-24)

The initial 6 ps reconnaissance (1 ps heating and 5 ps 300 K NVT) was screened
at every saved frame, including its exact starting endpoint: 121 configurations
and 28,245 water molecules. The closest observed water-O–acyl-C distance was
5.662 Å for WAT23286; its Ow–C–Ocarbonyl angle at that closest approach was
37.24°. No saved configuration met the exploratory combined near-attack
annotation (Ow–C≤3.5 Å and angle 95–125°). The final nearest distance was 5.786 Å,
compared with 6.246 Å initially. The acylenzyme remained covalent at the accepted
endpoint (C–OG1=1.310 Å; C–leaving-N=3.250 Å).

This is a limited hydration observation with the amine product retained and a
fixed exterior, not evidence that catalytic water cannot enter or that
hydrolysis is unfavorable. Water remains MM and therefore does not carry out
QM bond changes in this pilot. Heating and 300 K trajectory fractions are
reported separately. The PI authorized an additional 20 ps in four checkpointed
5 ps blocks to examine further approach before selecting any expanded-QM state.
No deacylation barrier or sampling-convergence claim is made.

The first accepted 5 ps continuation brought the analyzed trajectory to 11 ps
(221 saved configurations including heating and the exact initial endpoint).
WAT23286 reached a closest Ow–acyl-C distance of 5.422 Å at 9.7 ps, with an
Ow–C–Ocarbonyl angle of 47.59°. No water met the exploratory combined
near-attack annotation. The accepted 11 ps endpoint retained the acyl bond
(C–OG1=1.373 Å). These are interim hydration observations; sampling continues.


## N-terminal-relay acylation: retained endpoints and TS candidate (2026-11-25)

The reverse-activation and forward-acylation branches reached E–S-like and
acylenzyme-like states, respectively. Removing their reaction-coordinate
biases retained the respective connectivities in the same 12 Å movable model
with its original frozen exterior. Independent maximum gradients were
4.79e−6 and 9.88e−6 Eh/bohr. E–S C–OG1/C–Nleave distances were 2.963/1.380 Å,
whereas acylenzyme distances were 1.327/3.019 Å. The proton HG1 resided on OG1
in E–S and on the leaving nitrogen in acylenzyme, while Nalpha retained two
hydrogens at both endpoints. The shared window 033 source remained minimum-
unverified; its role here was a common exploratory relay-like seed.

Relative to the regenerated E–S endpoint, the combined driven physical PES
maximum was 16.31 kcal/mol, and the acylenzyme endpoint was 4.15 kcal/mol lower.
The forward dimer search converged to a candidate 16.312 kcal/mol above E–S
using independent same-Hamiltonian energies (−718.1008556 versus
−718.1268512 Eh). Its independent maximum gradient was 3.40e−5 Eh/bohr.
First-order curvature and downhill connectivity remain unverified. These PES
values are not activation free energies. The subsequent sampling status is
reported below.
The conformational reference/fast-QM accuracy and sampling qualifications in
the Methods still apply. The reverse candidate search was stopped after repeated SCC failures/resets,
large energy/curvature excursions and an E–S-like saved geometry. Its
SCC-contaminated curvature is not used for TS qualification.

A complementary extraction of the eight matched classical-MD CSVs found no
Tier A/B site-frame observation with Nalpha–Nleave ≤3.5 Å. Medians conditional
on Tier A/B were 5.99–6.34 Å. These descriptive distances reinforce that the
original attack/oxyanion-hole geometry filters do not establish proton-relay
preorganization; they are not new hard selection thresholds or evidence that
induced-fit/water-mediated pathways are impossible.


## Origin and limits of the retained TI1-like candidate (2026-11-25)

The retained window 033 candidate was selected from an existing biased QM/MM
MD trajectory (window 033, block 05, frame 46; recorded time 28.30 ps), then
released from the umbrella potential and optimized with the unchanged DFTB3
Hamiltonian, QM partition/proton inventory and 12 Å movable-region protocol.
C–OG1 lengthened from 1.556 to 1.740 Å, C–Nleave remained 1.490 Å and C–O
remained elongated at 1.309 Å; HG1 stayed on Nalpha at 1.050 Å. The independent
maximum gradient was 7.94e−6 Eh/bohr. Full-minimum curvature qualification was
unresolved, and the geometry-only classifier returned `unassigned`. We therefore
report a retained partially tetrahedral/addition-like candidate, rather than a
verified stable TI1 minimum or a finite-temperature intermediate lifetime.

A matched release from window 032 lost the addition contact (C–OG1=2.661 Å,
C–Nleave=1.371 Å, C–O=1.262 Å), although HG1 remained on Nalpha at 1.079 Å.
Its geometry-only `reactant_like` label describes loss of addition character,
not return to the neutral-Thr protonation microstate. Similar initial addition
distances and the same model/proton inventory led to different outcomes.
The results support conformational/environmental sensitivity; they do not
identify a unique stabilizing contact or demonstrate that an altered force
field, Asp protonation state or QM water caused retention. Reactive-state-
conditioned QM/MM sampling supplied a useful alternative starting arrangement,
but it did not itself establish an unbiased intermediate population.

### Bias-free release of coordinate-driving plateau images (2026-11-26)

Ten additional plateau-image releases (images 11–19 and 21) reached native
force convergence and passed independent maximum-gradient checks, all below
9.1×10⁻⁶ Eh/bohr. Image 20 reused the retained window 033 structure. Reaction-
coordinate biases were removed; the common 12 Å movable region and frozen
exterior were retained. The releases converged into two groups of addition-
like geometries rather than returning to the noncovalent E–S geometry.

| Starting images | C–OG1 (Å) | C–Nleave (Å) | Carbonyl C–O (Å) | Relative potential energy (kcal/mol) |
| --- | --- | --- | --- | --- |
| 11–15 | 1.808–1.811 | 1.476–1.477 | 1.300 | 0–0.012 |
| 16–19, 21 | 1.739–1.743 | 1.490 | 1.309 | 1.386–1.392 |

HG1 remained on Nalpha at approximately 1.050 Å in both groups. Energies
are relative to the lowest released endpoint (image 12) under the common
Hamiltonian and fixed exterior; they are neither free energies nor estimates
of basin populations. The elongated C–OG1 contacts support partially
tetrahedral/addition-like character but do not establish a conventional fully
formed covalent TI1. The geometry classifier remains `unassigned`.
No endpoint in this release series has been qualified as a local minimum.
Window033's full-Hessian verification remains inconclusive because of
unresolved eigenvalue signs; its subsequent selected-column repair failed
the numerical step-stability gate. Native acceptance and endpoint structures
are retained in `qmmm/pa6_flipped_model30/12_nterminal_relay/03_plateau_releases/`.

### Relay umbrella-sampling progress (2026-11-26)

All 57 windows completed 20 ps of production each (1.14 ns aggregate) by the
26 November observation. The first completed MBAR checkpoint used only the
first 5 ps/window: its highest sampled bin was 20.61 kcal/mol above the E–S
reference, with unsampled projection bins and insufficient effective sampling.
No global activation free energy is assigned. Later accepted native blocks
were temporarily excluded by a derived trajectory-time validation failure.
Analysis-only recovery regenerates their compact records with corrected time
serialization handling, preserving native inputs, trajectories and scientific
acceptance gates. The recovered cumulative 10–20 ps profiles filled the
earlier internal projection gap. At 15 and 20 ps, however, the sampled
reactant minimum lacked occupied neighboring bins, so the predeclared
reference-resolution gate withheld a global barrier. Local overlap and
effective-sampling gates also remained unmet. These estimates remain
preliminary; neither apparent shoulders nor a favorable maximum establish
a converged activation free energy.

## Why the N-terminal relay is a plausible lower-energy route (2026-11-25)

The relay offers a chemically plausible division of acid/base catalysis.
The neutral Thr233 alpha-amine can accept the hydroxyl proton, increasing
OG1 nucleophilicity, and the resulting alpha-ammonium group can subsequently
protonate the leaving nitrogen as addition disrupts amide conjugation and
C–N cleavage becomes favorable. This is consistent with the substrate-
hydrolysis mechanism calculated for human asparaginase III (R41), and with
an N-terminal proton donor in the cysteine Ntn-hydrolase study R54. These are
analogies, not evidence that Nyl12 shares every intermediate or rate-limiting
step. A neutral amide nitrogen has a resonance-delocalized lone pair and is a
poorer proton acceptor than an ordinary amine; proton delivery can become
more favorable after carbonyl addition changes that electronic structure.

Unlike direct OG1-to-leaving-N transfer during attack, a relay need not satisfy
a compressed OG1–H–Nleave–C four-center arrangement while preserving a useful
carbonyl-attack angle. The retained window 033 candidate provides direct
geometric evidence for delivery preorganization: Nalpha–HG1=1.050 Å,
HG1–Nleave=1.975 Å and Nalpha–HG1–Nleave=179.44 degrees. The released
acylenzyme instead has HG1–Nleave=1.026 Å and C–Nleave=3.019 Å. These distances
are consistent with the mapped relay connectivity; they do not determine
electronic bond orders, transmission coefficients or a TS ensemble. The
source-hashed measurements are in
`qmmm/pa6_flipped_model30/12_nterminal_relay/proton_relay_geometry_20261125.json`.

Formation of an OG1-anion/alpha-ammonium pair still has an energetic cost.
Local electrostatics and hydrogen bonding may offset that cost, while the
Phe113 backbone NH/Asn186 side-chain NH donors can stabilize developing
carbonyl-oxygen charge. Our present calculations have not isolated their
individual energetic contributions or established that a discrete ion-pair
minimum is necessary. Earlier direct paths and the present relay also have
different conformational histories and E–S references: their apparent PES
maxima cannot be subtracted to assign a relay-specific catalytic free-energy
advantage. The ongoing jointly normalized US/MBAR campaign is the next test;
for identical endpoints, a different route can lower the activation barrier
but cannot change the overall reaction free energy.
Hamiltonian accuracy, orthogonal sampling and conformational reference remain
independent qualifications. No additional chemical restraint or target barrier
was introduced to support this interpretation.
# PMF statistical reporting checkpoint, 26 November 2026

The preliminary N-terminal-relay PMF at 300 K contains 20 ps of accepted
production sampling in each of 57 umbrella windows (1.14 ns aggregate), with
3,150 configurations retained by the existing blockwise equilibration and
decorrelation procedure. Pointwise statistical uncertainty was assessed using
200 within-window resamples of complete 5 ps production blocks, retaining the
original blockwise selections and refitting MBAR for each resample. Histogram
edges and the sampled E–S reference bin were held fixed. All 43 occupied bins
were supported in all resamples. The largest sampled PMF value was
22.15 kcal mol⁻¹ relative to the fixed reference bin, with pointwise 95%
percentile limits of 20.64–23.33 kcal mol⁻¹ at that coordinate. These limits
describe a fixed-bin free-energy difference; they are not confidence limits
for a selected activation barrier. Basin-reference and sampling-convergence
criteria remain unresolved.

The visibly irregular profile coincides with uneven effective support.
For example, the bin centered at normalized path coordinate s=0.3125 contains
81 selected configurations but a bin-local weight effective sample size of
approximately 1.02; at s=0.1125, only five configurations are selected, with
weight effective sample size approximately 2.56. Statistical intervals are
conditional on the sampled configurations and do not exclude slower protein,
solvent or proton-transfer relaxation. The previous direct-seeded campaign
used 30 ps per window, 7,871 selected configurations and a different primary
coordinate and histogram grid; its smoother appearance alone does not imply
better convergence or permit a quantitative comparison of activation barriers.

In a selection sensitivity check, the same equilibration/correlation estimator
was applied once to each continuous 20 ps window rather than independently to
four successive 5 ps segments. The median statistical inefficiency increased
from 3.08 to 6.73 (maximum 11.73 versus 33.23); 2,840 configurations were
selected compared with 3,150 in the archived analysis. Thus the short-segment
procedure may miss correlations spanning segment boundaries, even though it
discards more configurations as putative equilibration. This diagnostic did
not replace the archived PMF or its selections; whole-window reanalysis and
time stability are required before quantitative barrier acceptance.

## Continuous-window sensitivity of the preliminary relay PMF

At the same 20 ps/window checkpoint, we concatenated the four continuous
production segments of each umbrella window before estimating equilibration
and correlation times. This procedure selected 2,840 configurations, compared
with 3,150 from segmentwise analysis. The largest sampled PMF value, located at
s=0.6875 under both analyses, increased from 22.15 to 25.32 kcal mol⁻¹ relative
to the same fixed E–S plotting reference. Using matched PyMBAR asymptotic
covariance estimates, the pointwise 95% intervals at that coordinate were
20.92–23.38 and 23.92–26.72 kcal mol⁻¹, respectively. The largest absolute
difference between profiles over their common occupied bins was
4.52 kcal mol⁻¹. Since both estimates use the same trajectory data, their
intervals do not constitute independent-replicate significance tests.

The continuous-window estimate used fewer configurations but had a larger
global target-weight effective sample size (29.29 versus 6.73). This does not
establish convergence: 46 of 57 windows retained fewer than 100 selected
configurations, and eight retained less than 5 ps after equilibration removal.
Two hundred within-window bootstrap refits of the globally decorrelated frames
gave pointwise percentile limits of 24.12–26.76 kcal mol⁻¹ at s=0.6875.
These resampling units differ from the archived five-ps block bootstrap;
matched analytical intervals were therefore used for the main comparison.
The sensitivity to selection policy and unresolved endpoint references
preclude a validated activation-free-energy claim at this checkpoint.

## Audit of extreme automatic production-data truncation

Time-series inspection of the eight latest automatic cutoffs showed that
extreme discards were not uniformly attributable to a sustained initial
transient. In activation window 002, the proton-coordination progress metric
had five-ps means of −0.0434, −0.0477, −0.0441 and −0.0461. Nonetheless, the
default lag-summation approximation selected a 17 ps discard; using full lag
summation moved the maximum cutoff to 6.85 ps. Window023 showed a substantial
initial change around5–6 ps and a later excursion; its 18.2 ps cutoff isolated
the final quieter suffix. Window024 exhibited a late change in the biased
acylation coordinate, so neither universal early truncation nor the automatic
latest-cutoff rule was established as a validated choice.

The latest-of-thirteen individual optima, followed by maximum-g thinning of
their common suffix, did not maximize the final common sample count. A
diagnostic 5 ps discard retained 18 configurations in window 023 versus 6 under
its automatic choice, and 18 versus 9 in window 002. These larger counts do
not establish equilibration and were not substituted into the reported PMF.
HG1 ownership and the two original N-terminal N–H bonds remained intact
throughout these eight trajectories, indicating that the cutoff-driving
fluctuations were not transfers of those protons between bonded owners.
The observed sensitivity requires further temporal and burn-in checks before
quantitative free-energy barriers can be accepted.

These observations qualify interpretation of the automatic discards. Chodera's
criterion maximizes an estimated effective sample count after truncation [R55];
it does not establish a unique physical equilibration time. Clark, Cole and
Michel showed that noisy correlation estimates can create spurious late
optima and that their tested truncation heuristics did not reliably identify
insufficient sampling [R56]. Their benchmark used synthetic series modeled
on protein–ligand free-energy data, providing methodological context rather
than system-specific validation for Nyl12 QM/MM trajectories. Our additional
latest-of-thirteen aggregation is a separate source of sensitivity identified
by the present audit. Neither the 18.2 ps automatic choice nor a universal
5 ps replacement is therefore established as a validated policy. The current
confidence intervals describe conditional statistical uncertainty and do not
resolve incomplete conformational sampling or uncertainty in burn-in selection
[R57].

## Direct-route umbrella sampling reanalyzed with the common protocol

The existing direct-NEB-seeded data were reanalyzed with the same fixed 5 ps
production discard, all-frame MBAR estimator, three-CV projection algorithm,
histogram grid, fixed E–S reference and contiguous-block bootstrap procedure as
the relay data. The 25 ps comparison retained 25,200 direct and 22,800 relay frames;
the full 30 ps direct analysis retained 31,500 frames. Bias energies were evaluated
using each campaign's actual native restraints. All 378 direct production
segments passed source, timing, distance and cross-bias parity checks.

| Sampling campaign | Production/window | Sampled maximum, kcal/mol | Pointwise 95% interval at maximum |
|---|---:|---:|---|
| Direct-NEB-seeded | 25 ps | 50.920 | Unresolved (194/200 draws support bin) |
| Direct-NEB-seeded | 30 ps | 50.947 | Unresolved (195/200 draws support bin) |
| N-terminal-relay-seeded | 25 ps | 24.807 | 23.938–25.553 |

The direct maximum occurs at s=0.4125 and contains only 15 frames, including no
additional visits in the final 5 ps. Missing-bin draws were retained as unsupported
and no finite interval was assigned. This is not evidence of a converged
50.9 kcal/mol activation barrier. At 25 ps, varying the initial discard from 0 to
10 ps changes the direct maximum from 49.229 to 52.670 kcal/mol; early/late halves
peak at 50.333 and 48.540 kcal/mol. The corresponding relay temporal maxima are
23.008 and 26.318 kcal/mol. Connected MBAR networks and relatively narrow bands
elsewhere do not remove this sampling sensitivity.

Direct-seeded sampling also visits the N-terminal proton channel: HG1 is nearest
to Nα in 2,763/25,200 retained frames at 25 ps and 3,463/31,500 at 30 ps. These are
biased-ensemble nearest-owner counts, not equilibrium populations or covalent
assignments. No such frames were censored. The comparison therefore does not
isolate a pure direct mechanism or establish a mechanism-specific rate ratio.

The historical 47.05 kcal/mol direct profile was a q_acyl marginal, whereas this
revision uses the same three-CV projection convention as the relay. Its changed
height must not be attributed to new MD sampling alone. Each path retains its
own reference geometry, so identical s labels do not mean identical molecular
states. The physical audit found identical topology bytes, QM/active selections,
charge and boxes; exterior positions agree within 6.32 × 10⁻⁶ Å. SCC tolerances differ
(10⁻¹⁰ direct, 10⁻¹² relay with tight population convergence). Current 3ob hashes
match the relay record, but historical direct-era hashes were not recorded.
These limitations preclude calling this a fully qualified matched kinetic
comparison. The ongoing relay sampling and queued 60 ps continuation were left
unchanged. Figures, numerical reports and source identities are in the direct
campaign's `plots/` and `analysis/fixed_burnin_20261126/` directories.

## Fixed-burn-in reanalysis of the 25 ps relay checkpoint

All 57 windows completed 25 ps of production. Native heating and equilibration
were excluded, and an additional fixed 5 ps production discard retained 20 ps
and 400 consecutive configurations per window (22,800 frames total). This
source-bound reanalysis used identical physical Hamiltonian, umbrella biases,
projection, histogram edges and E–S plotting reference. No configurations
were excluded by proton ownership or catalytic geometry.

The highest sampled PMF value was **24.807 kcal/mol at s = 0.6875**, relative
to the fixed sampled E–S reference bin. The pointwise 95% percentile interval
at that coordinate was **23.938–25.553 kcal/mol**, from 200 full MBAR refits
resampling contiguous 5 ps chunks within each window. This is a conditional
interval at the reported bin, not a confidence interval for a selected global
activation barrier. Each window provided only four such chunks. All 200
bootstrap fits remained connected; 43 of 45 populated bins had support in
every draw. Intervals were not plotted for the two incompletely supported
terminal bins. Resampling 2.5 ps chunks gave 24.151–25.449 kcal/mol at the same
coordinate, but agreement between these block sizes does not exclude slower
relaxation.

| Production burn-in | Highest sampled PMF, kcal/mol |
|---|---:|
| 0 ps | 24.458 |
| 2.5 ps | 24.546 |
| 5 ps, provisional primary analysis | 24.807 |
| 10 ps | 25.495 |

The temporal comparison was more concerning than the initial-discard
sensitivity: the 5–15 ps and 15–25 ps profiles reached **23.008** and
**26.318 kcal/mol**, respectively. The late profile differed from the combined
profile by up to 4.302 kcal/mol over common populated bins. Thus the relatively
narrow conditional bootstrap band did not establish temporal convergence.
The largest estimated g × frame interval was 5.326 ps in activation window026
for the HG1–leaving-N distance (5.192 ps in window025), further cautioning
against interpreting 5 ps chunks as fully independent. These estimates are
themselves uncertain on short records [R56–R58].

The global target-weight Kish ESS was 1.72 before accounting for temporal
correlation; the corresponding bin-local weight ESS values at the displayed
reference and maximum were 114.2 and 167.8. These measure different aspects of
reweighting concentration and are not independent-sample counts. No converged
activation free energy was accepted. The older automatically thinned estimate
had an unresolved basin-reference gate; its gate labels were not transferred
to the all-frame estimate. In the new histogram, the candidate E–S and acyl
minima lie inside the declared search intervals at s = −0.0125 and 1.0375,
respectively, with occupied neighboring bins. However, the acyl minimum has
only 27 frames and bin-local Kish ESS 1.24, and the next bin has one frame.
Numerical occupancy therefore does not establish a well-sampled product basin.
Its early/late minimum also shifts in position and free energy. Further sampling
and basin/initialization checks remain necessary; neither a low sampled
maximum nor narrow conditional intervals justify adjusting the model to
match a desired rate.

The existing US trajectories and queued extension to 60 ps/window were left
running. The new analysis publisher applies this fixed protocol at subsequent
complete 5 ps checkpoints. Evidence is in
`full_path_300K/analysis/fixed_burnin_20261126/fixed_25ps_analysis.json`, with
PMF, burn-in/temporal and block-size sensitivity figures in the campaign's
existing `plots/` directory. Methods and bibliography provide the statistical
and recent QM/MM precedents [R55–R60].


### Forty-five-picosecond support audit and corrective activation sampling

The 45 ps/window relay estimate had a sampled maximum of 25.803 kcal/mol at
s = 0.6875 (conditional pointwise 95% interval 25.159–26.307 kcal/mol at that
fixed bin). Temporal-half maxima of 24.807 and 26.653 kcal/mol remained
inconsistent, and the estimate was not accepted as converged. Persistent
early structure was traced to both coordinate projection and poor reweighted
support. At s = 0.1625, 29.7% of bin weight mapped exactly to a path corner;
at s = 0.2375 and 0.2625, single configurations contributed 96.5% and 92.6%
of bin weight, respectively (Kish ESS 1.07 and 1.16). Narrow intervals therefore
did not establish that these features represented physical minima or barriers.

Physical two-dimensional diagnostics showed important configurations around
q_acyl = −1.5 to −1.75 Å outside the existing activation-center line. Projection
also assigned appreciable early progress to changes in unrestrained q_del
while HG1 remained on OG1. A differentiable-coordinate sensitivity reduced
corner accumulation but did not resolve the missing configurational coverage.
A marginal along q_act alone was inappropriate for the complete reaction
because it combined activation and product configurations at similar q_act.
Accordingly, neither visually smoothing the original profile nor interpreting
the alternate marginal as a revised full-path barrier was justified.

All four targeted diagnostic simulations completed without unresolved SCC
failures. The reciprocal activation starts retained different q_del
distributions (histogram intersections 0.136 and 0.262), while both product
extensions retained acyl geometry and gave q_del intersections of 0.266 and
0.300 with their respective neighbors. These short checks did not demonstrate
equilibration. On 27 November we launched the specified 33-state physical-CV
activation supplement and continued all four diagnostics toward 30 ps. These
calculations are ongoing; no corrected converged PMF is claimed here.

Evidence: relay `full_path_300K/analysis/fixed_burnin_20261126/` directories
`physical_coordinate_diagnostic_20261127/` and `targeted_sampling_20261126/`;
new native inputs are in `full_path_300K/activation_support_20261127/`.

### Distance-resolved sampling diagnosis at 45 ps per window

Five interatomic-distance traces were aligned to the 5,130-frame visualization
trajectory. Independent windows were separated, and no continuous kinetic
trajectory was inferred from their concatenation. Statistics used all 45,600
native configurations retained after the common initial 5 ps production
discard, rather than the downsampled visualization frames. Every available
distance-difference identity was reproduced within 10⁻⁶ Å; six independent
NetCDF/DCD comparisons agreed within 1.95×10⁻⁷ Å.

| Activation window | HG1–leaving-N mean change, late minus early (Å) | Early/late histogram intersection | C–OG1 mean change (Å) |
|---|---:|---:|---:|
| 26 | +1.534 | 0.000 | +0.122 |
| 27 | +1.536 | 0.000 | +0.186 |
| 28 | +1.616 | 0.000 | +0.168 |

Here early and late denote production 5.05–10 and 40.05–45 ps; histogram
intersection uses common 0.05 Å bins. In these windows HG1 remained associated
with the N-terminal nitrogen at approximately 1.05 Å. The large change in its
distance to the leaving nitrogen therefore reflects geometric rearrangement
while the activation umbrellas bias q_act and q_acyl, leaving q_del unrestrained.
It identifies incomplete relaxation beyond the early projection artifact.
The estimated statistical-inefficiency timescale gΔt reached 11.76 ps for this
distance. Because the estimate presumes stationarity, it is itself uncertain
in a drifting record; the 5 ps block-bootstrap bands do not establish total
uncertainty or convergence. These observations motivate late-block and
independent-start checks, not a post hoc discard chosen to hide the drift.

The biased-window sequence displays HG1 moving from OG1 to Nα and subsequently
to the leaving nitrogen, together with C–OG1 shortening and C–N elongation.
This confirms that the sampled structures span the intended chemical
connectivity changes, but does not establish their unbiased populations,
kinetics, a stable tetrahedral minimum or a converged activation free energy.
The tracked H1/H2 records contain no return to OG1; three isolated H2
nearest-heavy-atom reassignments require structural context before mechanistic
interpretation. Complete tables and figures are in relay
`full_path_300K/plots/reaction_distance_statistics_45ps_20261127/`.

### Thirty-picosecond relay PMF and endpoint diagnostics (26 November; preliminary)

Using the common fixed 5 ps discard once per continuous production window,
the 30 ps/window N-terminal-relay profile had a sampled maximum of 25.042
kcal mol−1 (conditional pointwise 95% block-bootstrap interval 24.285–25.697).
The early/late temporal-half maxima were 23.578 and 26.149 kcal mol−1; a
converged activation free energy is not established. The beginning of the
projected profile contains a persistent coordinate contribution: 4,841 of
28,500 retained frames (16.99%) project exactly onto internal polyline vertices,
including 533/1,666 frames in the bin centered at s=0.1625. A subsequent single-thread MBAR refit reproduced the saved primary PMF
exactly and retained per-frame weights. Exact vertex projections contribute
32.728% of the s=0.1625 bin weight, but only 0.203% at s=0.1875 despite its
substantial raw vertex count. Thus projection pileup explains part of the
local structure rather than the whole early profile. Earlier oscillations
without vertex pileup cannot be assigned to this cause. The bins at s=1.0375/1.0625 lie
beyond the reference endpoint and have Kish weight ESS=1.248/1.000; the last bin
contains one frame and has no resolved bootstrap interval. They cannot establish
product-basin thermodynamics. Sampling continues to 60 ps/window. Primary plots
remain unchanged while separately labeled coordinate/binning sensitivities are
examined; smoothing appearance is not a convergence criterion.

A separately specified differentiable path-coordinate projection removed exact
corner coincidences, but retained early oscillations (nominal PMF values at
s=0.1375/0.1625/0.1875: 2.827/2.231/2.373 kcal mol−1); its sampled maximum
and reference differ from the primary coordinate, so this is a coordinate
diagnostic, not a replacement PMF or a revised barrier. Endpoint reweighting
also shows that three delivery-window-026 frames carry 90.46% of the globally
normalized unbiased MBAR weight; the penultimate and final bins have weight ESS 1.248 and
1.000. The tail therefore does not establish a product minimum. In activation
windows 021/022 the biased two-dimensional coordinates overlap (histogram
intersection 0.556), while mean unrestrained q_del remains −2.663/−1.913 Å,
respectively. Reciprocal-start sampling is needed to test relaxation at these
biases; overlap alone does not establish equilibration. The activation-030 /
delivery-001 junction remains connected (minimum overlap 0.110), although this
does not by itself establish adequate sampling.

The same-weight half-bin-offset and double-width histogram sensitivities
changed early peak locations/heights without removing the overall early
structure. The s=1.0375 estimate was dominated by one frame (89.013% of its
weight, delivery window 026 at 5.50 ps production); at s=0.2375 a single frame
contributed 98.416% (activation window 014 at 9.05 ps). Both follow the fixed
5 ps discard but remain isolated high-weight observations. These diagnostics
motivate improved local sampling and checks of the coordinate measure; they
do not justify selecting a discard or smoothing rule to obtain a desired barrier.


## Relay supporting-information record (27 November 2026)

The [supporting-information draft](SUPPORTING_INFORMATION_DRAFT.md) consolidates
the actual coordinate-driven relay seed construction, atom mapping, native
two-CV biases, fixed-discard/global-MBAR analysis, ESS definitions and the
45 ps support/drift diagnostics with source and figure links. It distinguishes
the running 33-state activation supplement and four continuation checks from
validated convergence; the original dated analyses above remain historical
evidence. Initial TI1 minimum qualification and TS validation remain unresolved.

### Provisional templates from the PMF-maximum bin and earlier shoulder

Stratified selection from the frozen75 ps/window analysis produced three actual
maximum-bin snapshots (s=0.687461,0.695998,0.688329; required interval
0.675 ≤ s < 0.700) and one independently selected shoulder snapshot
(s=0.420246). Native source coordinates/cell, frame/time, five reaction distances,
three CVs and proton inventory passed independent exported-restart checks.
No severe nonbonded heavy contacts were detected by the specified audit.

The peak representatives have OG1–C=1.453–1.483 Å, scissile C–N=1.783–1.849 Å,
Nalpha–HG1=1.168–1.210 Å and Nleave–HG1=1.490–1.517 Å. These geometries are
consistent with an acylation transition region involving C–N cleavage and
proton delivery from the N terminus toward the leaving nitrogen. The earlier
shoulder representative has OG1–C=2.050 Å and C–N=1.440 Å, corresponding to an
earlier approach/addition-like configuration rather than a conventional fully
formed tetrahedral adduct. Distances alone assign neither electronic bond order
nor a first-order saddle point. These are provisional US-derived design-input
candidates; native design-parser qualification and sampling/TS validation are
separate acceptance gates. No new sequences were generated from these exports.

## Current sampling and hydration checkpoint — 29 November 2026

All 57 original relay windows reached 100 ps production and all 65 earlier
supplemental histories reached 30 ps. These sources contain 140,800 observations
after the once-only 5 ps production discard. The ongoing controlled corrective
comparison uses an explicitly frozen 139,200-observation baseline; it is not
the final canonical merge of every later accepted observation. New histories
remain in their initial finite allocation, and sampling convergence is unresolved.

The main acylenzyme hydration trajectory completed 101 ps. Two forked replicas
each contributed 5 ps distinct accepted sampling at the audit, giving 111 ps
and 2,221 distinct saved frames; summing their full inherited time axes would
double-count shared prefixes. No observation met both O_water–C_acyl≤3.5 Å
and attack angle 95–125°. The closest approach was 3.9436 Å at 80.08° and also
lacked a suitable direct base contact. These data do not establish a reactive
deacylation configuration or barrier. Waters remained in the MM subsystem;
reactive calculations require an explicitly validated QM-water model.

A three-parent exploratory LigandMPNN pilot generated 24 unique sequences
that passed sequence-protection and four-copy tie checks. These are provisional
designs, not experimentally or computationally validated activity improvements.


## Expanded relay sampling checkpoint — 29 November evening

A native-validated global MBAR fit combined 146 histories and 143,200 retained
observations: 57 original windows at 100 ps, 65 earlier supplemental histories at
30 ps and 24 new controls at 10 ps. After discarding the first 5 ps once per history,
each new control contributed one retained 5 ps block. The fixed BGP projected
profile reached 26.714 kcal/mol at s=0.6875 relative to its first fixed reference
cell. This is a provisional profile maximum rather than a validated activation
free energy. Matching paired-block confidence intervals were not eligible at
this horizon, and no uncertainty band from another dataset was reused.

The peak bin had weight ESS approximately 602, but individual critical bins
near s=0.3875 and 0.7625–0.8125 remained dominated by few weighted observations
(ESS approximately 1.7–6.3). A connected MBAR graph and improved peak support
therefore did not establish global sampling convergence. The 28 new
three-coordinate histories had no eligible contribution to this fit.

An independent five-distance audit identified a limitation in early projected
progress. Reference OG1–carbonyl-C initially shortened and then lengthened
before addition. The weighted umbrella ensemble showed a larger retreat
(2.781 to 3.842 Å across early bins) while HG1 remained on OG1. Within one
history, widely separated progress values occurred with nearly unchanged
OG1–C distance. Thus a progress-sorted movie does not establish a physical
approach–retreat mechanism. Atom mapping and native restraint signs passed;
joint physical-coordinate support, endpoint basins and opposite-start agreement
remain requirements for interpreting the corrective sampling and barrier.

Within a declared intact-amide activation domain, 1,596 shared-proton
observations had weight ESS 238, and unsmoothed physical proton-coordinate
profiles were continuous at two bin widths. The conditional proton-state
basin difference was +11.61 kcal/mol. This is an uphill population penalty
in a restricted domain, not the overall activation free energy. The sharp
projected feature therefore combines coordinate aliasing with potentially
real thermodynamic cost. Finite history support and unresolved starting-state
consistency prevent a convergence claim; smoothing would not resolve them.


## Expanded sequence-mask pilot and relay checkpoint — 30 November 2026

A finite exploratory pilot generated 48 unique four-copy-tied sequences using
four protection masks and two reaction-state parents. Of 98 planned matched
WT/design predictions, 91 completed and 90 passed native chemical/assembly QC.
The rejected model had backbone-bond violations. Thirty-nine models (WT and
19 designs) completed force-converged Amber relaxation and passed endpoint
chemistry and assembly checks. Remaining incompleteness arose predominantly
from the predefined launch cutoff, not observed minimizer failures. Eighteen
designs and WT had both relaxed prediction seeds available.

WT passed positive-phi Tier A/B geometry at all four sites in both relaxed
models. The strongest two-seed design leads, tail_43 and tail_44, each passed
seven of eight sites. Their backbone RMSDs to the common maximum-bin parent
were 1.86–2.04 and 2.08–2.32 Å, versus 2.48–2.59 Å for WT. Catalytic heavy-atom
RMSDs after whole-backbone fitting overlapped WT (eight-site means 1.28,1.21
and 1.23 Å, respectively). Native protein-aligned protomer–ligand ipSAE2
means were 0.01788 and 0.02126, below WT 0.03171. These observations motivate
matched dynamic follow-up but do not demonstrate improved binding, processing
or catalytic activity. Both leads arose from the combined-release arm, but
unequal completed subsets and broad sequence differences preclude a causal
tail-effect conclusion. All L235-enabled sequences retained Leu235.

All 52 finite corrective relay histories subsequently reached 15 ps production.
The most extensive canonical MBAR fit contains 174 histories and 151,200
observations after the fixed once-only 5 ps discard and exact prefix replacement.
Its fixed BGP projected maximum is 26.1881 kcal/mol at s=0.6875 relative to
the first reporter bin, compared with the preceding 26.714 value. This remains
a diagnostic maximum, rather than a validated activation free energy, because
physical endpoint basins and chemical-coordinate interpretation are unresolved.
Matching conditional intervals remain pending. Chronological-half maxima are
26.0332 and 26.3065 kcal/mol (difference 0.2733), while the greatest BGP bin
difference is 1.5744 kcal/mol at the endpoint. Peak stability therefore does
not establish endpoint or full-path convergence.

The global overlap network is connected, yet late bins near s=0.7625–0.8125
have frame-weight ESS only 3.43–6.56. Single observations can supply 37.9–52.5%
of their mass despite appreciable neighboring biased-ensemble overlap. Thus
local rare joint configurations, not simply absent one-dimensional umbrella
targets, remain important. The maximum bin has frame-weight ESS 602 but
history-weight ESS 4.23; neither is an autocorrelation-corrected independent
sample count. New paired activation histories show repeated proton-owner
switches at center 06, while residual paired histogram differences persist.
No global sampling-convergence or viable-barrier claim is made from this fit.


### Matched structural assessment of the expanded sequence pilot

At the30November afternoon checkpoint,75 Amber endpoints were accepted,
including39 previously accepted models and36 additional endpoints. The
remaining15 native-QC-passing models had not yet completed relaxation.
Two designs,tail11 andtail28, matched WT's positive-phi TierA/B geometry
at all four sites in both matched prediction seeds. Tail28 also matched WT's
seven of eight TierA instances; tail11 had five. Mean post-Amber backbone
RMSDs to the maximum-bin parent were2.531Å(WT),2.360Å(tail11) and2.826Å(tail28),
using the best proper-rotation/protomer permutation. Mean catalytic heavy-atom
RMSDs after whole-backbone fitting were1.234,1.069 and1.387Å, respectively.
These distinct fit definitions are retained rather than pooled into one score.

Native alpha/beta ipSAE2 remained below WT for both designs, particularlytail11;
interprotomer scores were higher descriptively. Interprotomer label permutations
and native directional normalization limit a direct spatial-interface comparison.
All individual interfaces, directions, raw native ipTM components and contact
maps are retained. A minimized geometric tie and comparable protein structure
do not establish enhanced activity or preserved precursor maturation. Full
four-site/seed evidence is in analysis/design_review_20261130_afternoon/.


### Including surrounding protein chains does not remove ligand-confidence differences

In the ten-model WT/four-lead comparison, all40 ligands had identical
protein-aligned scores for the5Å contacting-chain union and the all-eight-chain
control. Independent original-PAE/token recomputation agreed within1e-12;
each winning all-chain reference frame was already in the contacting set.
Mean scores over four molecules and two seeds were0.03171(WT),0.02083(design11),
0.01618(design28),0.01790(design43) and0.02126(design44). These descriptive
means do not treat the eight nested site observations as independent biological
replicates. Thus similar relaxed catalytic geometry does not yet imply equal
native ligand confidence, affinity or catalytic activity. The flexible,
out-of-distribution PA6 ligand and low WT scores limit absolute interpretation.

### Audit of the design-ranking evidence

The sequence-level ranking audit identified missing QC fields in the compiled
master table for endpoints completed after the first report. Missing cells were
not interpreted as failed chemistry or accepted models. A versioned adapter
instead reads and hashes the explicit per-case native/Amber acceptance receipts,
checks case identity and rejects contradictory populated values. This correction
changes reporting completeness rather than the structures, relaxation protocol
or original scientific acceptance records. Nearest-amide diagnostic rows are
also kept separate from the best positive-phi amide/site screen. Candidate ranks
remain structural hypotheses, not evidence of improved turnover or affinity.

Under the prespecified paired-seed pose-recovery screen, six of the 48 original
redesigns retained at least one positive-phi A/B site in both predictions.
Two leads (registered aliases ending11 and28) recovered A/B geometry at all four
sites in both relaxed models, matching WT site recovery. Native ligand
confidence remained below WT, and no improved catalytic efficiency is inferred.
The remaining cases and the separate 314-variable-position cohort are retained
in the audit rather than silently excluded or combined across unequal protocols.

### Late-region support and expanded redesign sampling

The completed192-history relay pool contains158,400 retained observations and
has a projected BGP maximum of26.2429kcal/mol at s=0.6875. This remains a
diagnostic PMF maximum rather than a validated physical activation barrier.
Late-region weight concentration persists despite additional trajectories.
The recent opposite-start histories converge to leaving-N HG1 ownership in
the retained data but seldom visit the joint coordinates contributing the
largest target-state weights; targeted stronger joint umbrellas were therefore
prepared rather than uniformly extending all histories.

The original314-variable-position pilot did not yield reproducible paired-seed
A/B recovery. A new balanced144-sequence campaign samples the established227-,
228- and237-variable-position masks across two qualified original TS parents.
Two matched prediction seeds and the qualified official-Boltz/server workflow
are retained. The expansion is a prospective structural screen and does not
assume that increased sample count ensures catalytic improvement.

### Register audit of two broad-mask models

For full_06 seed2026113003, the nearest and positive-phi A/B selections coincide
at the central amide in all four sites: inspection/source C54, carboxyl-end
register2, yielding model acyl/leaving products2+2. Signed phi values are
+75.041,+75.836,+74.028,+72.965 degrees at AE/BF/CG/DH. For full_10 in the same
seed, all four select inspection/source C55 (native predictor C53), carboxyl-end
register1, yielding acyl/leaving3+1. Its phi values are
+78.080,+78.261,+82.947,+75.659 degrees. Thus both local poses have the desired
positive sign while occupying different binding registers. In particular,
terminal cleavage predicts L3+L1; it does not demonstrate exclusive L1 release.

The direct-seeded55ps PMF's sharp maximum at s=0.4125 is plotted point27, not
native window020. It has15 frames and weight ESS10.40 but effective history
ESS2.19; windows030/028 contribute94.35% of its target-state weight. The late
retained half has no observations in that bin, and only191/200 bootstrap draws
support it, so the qualified pointwise interval is omitted. Its broad high-free-
energy region persists under diagnostic BGP reprojection; no exact projection-
corner pileup occurs in the maximum itself. These findings motivate targeted
proton-coordinate/opposite-start diagnostics, rather than smoothing the curve
or treating moderately sized frame ESS as evidence of convergence.

These models establish that the structural screen can recover both central
(2+2) and terminal (3+1) registers. Subsequent maximum-bin-template redesign
batches will aim for equal representation of the two registers among
qualified relaxed models, using their observed positive-phi site
assignments. This balance is a prospective sampling target. Experimental
turnover and product selectivity remain to be measured.

### Completed acylenzyme hydration and the product-access hypothesis

The completed branches provide 151 distinct ps (150 ps at 300 K plus 1 ps
heating), with shared trajectory prefixes counted once. None meets the stated
water near-attack geometry screen. A 101-QM-atom nonreactive relaxation retained
the acylenzyme and electronic convergence but did not reach the stationary-point
force criterion; its selected water receded to 5.171 Å / 83.04°. The retained
amine-ended product is fully movable and has a neutral NH2 head but a net −1
formal charge owing to its carboxylate terminus. Product occlusion remains a
hypothesis; it is not established by the negative hydration screen. Controlled
product-clearance and separately equilibrated product-released models are
prospective tests, not completed reaction pathways or free-energy calculations.

### Reproducible geometry recovery in the expanded sequence screen

At the pinned 1 December 22:15 EST inspection checkpoint, 26 models from
24 sequences had at least three post-relaxation Tier A sites, including
16 AAAA models. These are counts in the published inspection subset, not a
campaign-wide success rate. N12-v237-T9var-L235var-balanced_012 recovered
AAAA in both seeds; N12-v228-T9fix-L235var-28 recovered AABA and AAAA.
The same two cached WT controls recovered AAAA and BAAA, with four A/B
sites in each. Reuse of those controls across cohorts is not additional WT
replication, and four sites within one tetramer are correlated observations.

The balanced012 models select 2+2 cleavage configurations at every site;
tail28 and WT select 3+1. All selected signed phi values are positive.
Median catalytic heavy-atom RMSD to the common maximum-bin parent is
1.241–1.248 Å for balanced012, 1.281–1.469 Å for tail28 and 1.282–1.328 Å
for WT across two seeds. Both designs have lower native ligand ipTM and
protein-aligned substrate/contact-chain-union ipSAE2 than WT. Stronger main
alpha–alpha interface scores coexist with weaker alpha/beta scores; there
is no uniform confidence improvement. These mixed metrics support further
structural/dynamic assessment rather than a claim of enhanced catalytic
activity. Confidence belongs to the native prediction; geometry belongs to
the relaxed structure. Full directional scores, normalization counts, atom
names, ligand assignments and register measurements are retained in the
private source-hashed review. No calibrated confidence cutoff or activity
model is inferred from these selected examples.

### Methodological implications of the PETase precedent

Burgin et al. examined both half-reactions and removed the first product before
re-equilibrating their deacylation model [R69]. Their results also illustrate
that a tetrahedral geometry need not be a metastable intermediate. These
observations motivate a retained/released-product hydration comparison and
validation of the Nyl12 transition region, without transferring PETase's
catalytic residues, reaction coordinate or numerical barrier to Nyl12.

The present projected maxima and selected redesign parents remain conditional
on the sampled reaction states. Persistent proton-state initialization effects
require explicit joint-coordinate assessment. A narrow MBAR interval, two
geometrically connected endpoints or a smooth projection cannot certify a
transition-state ensemble. No committor, transition-path-sampling or dynamical
transmission-coefficient result is claimed for the current Nyl12 campaign.

### Opposite-start tests expose a hidden proton coordinate

In the direct-seeded window026 diagnostics, retained shared-proton starts and
Nalpha-protonated starts have disjoint empirical joint-coordinate histograms.
At window027 one shared start moves toward Nalpha, without repeated deep-state
exchange. All nine qualified N/O-bound QM hydrogens were audited; the two
original Nalpha hydrogens remain attached, so the difference is not a hidden
substitution of which proton reaches the leaving nitrogen. These initial
5ps retained histories do not establish equilibrium populations. Four new
midpoint histories therefore resolve q_act while preserving the old two
bias terms and exact exterior. Their launch and native acceptance do not
constitute improved global PMF convergence.

Early, excluded preparation/first-discard blocks of the new relay histories
approach q_del=.473–.525Å, closer to the target.4Å than the older population.
No common10ps checkpoint yet exists for those12 histories; these observations
are geometric diagnostics, not samples in a new204-state free-energy fit.

Compiled-build and tighter-SCF comparisons at three direct native geometries
showed identical energies and all12495 measured active-force components.
Changing the frozen exterior by up to3.815e−6Å produced small but detectable
energy/force changes and failed prospectively fixed sensitivity tolerances.
The original exterior is retained, frozen forces are not claimed measured,
and the diagnostic proton histories are not automatically pooled.


### Updated proton and hydration diagnostics, 2 December 2026

All ten direct diagnostic histories completed 15 ps production, leaving 10 ps
per history after the once-only 5 ps discard. The four additional q_act-biased
histories retained HG1 on Nalpha in every saved production frame. None reached
within 0.3 Å of its intended midpoint target. Agreement between opposite starts
therefore reflects occupancy of the same Nalpha basin; it does not demonstrate
reversible exchange across the proton-transfer region. The original shared and
Nalpha starts remain separated. All nine real QM N/O-bound hydrogens were
examined, retaining ambiguous shared assignments explicitly.

The new relay point combines 204 histories and 160,800 retained frames. Its
BGP projected maximum remains 26.243 kcal/mol; the weakest bin still has weight
ESS 3.76 and a largest single-frame contribution of 50.87%. Additional sampling
has not yet resolved this local support deficiency. The matching confidence
analysis is pending. The direct 65 ps analysis uses a different, hard-polyline
projection and retains a sparsely sampled maximum; its numerical height is
not presented as a matched, converged mechanistic barrier comparison.

In the four matched retained/removed-product hydration replicas, the first
5 ps production provides 100 saved configurations per replica after excluded
heating and equilibration. No water meets the joint distance/attack-angle
criterion, even with the product removed. The closest water remains 4.66–4.78 Å
from the acyl carbon in the four replicas; angles at these closest approaches
are 61–77 degrees. Occasional product-NH donation to water is distinct from
general-base acceptance of a water proton. A static attack-cone screen reveals
some additional geometric space after product removal, but acyl-chain and
protein atoms continue to obstruct most candidate positions. These short
trajectories support further assessment of access and acyl orientation, without
establishing an equilibrium product effect or a deacylation pathway.


A one-bin analysis at BGP progress 0.75–0.775 distinguishes a lack of raw
configurations from a lack of statistical support. Although the bin contains
1,563 saved configurations, its weight ESS is only 3.76. Its largest contribution
is a new target1 validation trajectory frame, with joint coordinates
(q_acyl, q_act, q_del) = (0.9730, 1.3053, 0.3794) Å. This is a rare tail of the
new target1 population, whose mean coordinates are approximately
(0.82–0.84, 1.21–1.23, 0.473–0.483) Å. The other two new target groups do not
visit this progress bin. Thus the similar projected profile does not imply
that the newly sampled data were omitted; their joint-coordinate coverage
remains poorly matched to the configurations carrying most reweighted probability.
Targeted joint-tail sampling is the prospective correction.


### Direct-peak targeting and hydration update, 2 December evening

The direct profile's fifteen maximum-bin configurations all occur in the early
retained half, with none in the late half. They originate from windows 27, 28
and 30. Their median (q_acyl,q_act,q_del) is approximately
(−0.129,−0.671,1.089) Å, while q_h has median 0.396 Å. Thus the earlier window26
midpoint tests do not directly target the observed maximum-bin population.
The abrupt coefficient-50 test also exposes a numerical preparation failure:
HG1 moves away from all three monitored donor/acceptor atoms before the first
unconverged SCC step. A zero MD exit status does not validate these forces.
Those data remain excluded from production evidence. A new, explicitly
diagnostic three-coordinate test targets the measured peak features, using
qualified full native starting contexts, gradual preparation and a smaller
time step. It does not recreate unavailable full coordinates from sparse
historical peak records or establish a transition state by construction.

The extended product-state hydration comparison still has zero near-attack
configurations in 1,800 accepted saved production frames (20 ps per retained
replica and 25 ps per removed replica). Closest water approaches range from
4.15 to 4.65 Å and retain unsuitable attack angles. Product removal has not
yet supplied an attacking-water starting geometry. A bounded matched extension
continues the comparison without changing the water QM/MM treatment.


The matching 204-history relay uncertainty calculation subsequently completed.
All 204 history lineages, including the twelve new histories, enter 200 global
block-bootstrap refits. Source/input binding and point/weight parity passed.
The maximum-bin BGP conditional interval is 25.8845–26.5665 kcal/mol. Its close
agreement with the earlier interval does not indicate reuse: 39 of 40 BGP
interval bins changed. This conditional precision remains distinct from the
unresolved physical support and concentrated weights in the late region.


The expanded paired structural screen identifies eight sequences with four
positive-phi Tier A sites in both prediction seeds, compared with four and
three Tier A sites for WT. Seven candidates select 3+1 registers and one
selects 2+2. Two new candidates retain worse-seed protein-interface ipTM above
WT, but ligand contact-union ipSAE2 remains below WT for all eight. These
results support structural prioritization while leaving expression, precursor
maturation, substrate persistence and hydrolytic activity unresolved. The SI
table reports registered aliases, actual substitutions and matched metrics.

### Paired structural screen after the 96-design continuation

The latest 312-design comparison has 297 complete seed pairs. Eleven
sequences achieve positive-phi Tier A at all four sites in both seeds
(3.5% of generated designs in this ranking and 3.7% of complete pairs).
Seventy-two of 606 accepted design models achieve AAAA individually.
The 96-sequence continuation contributes 192 accepted models, including
17 individual AAAA models, with no AAAA sequence reproduced in both seeds.
Thirty-one sequences retain at least three A/B sites in both seeds. The
matched WT controls yield four and three Tier A sites, with four A/B sites
in both seeds. Selection therefore uses paired geometry, catalytic
alignment, protein and substrate interface metrics and sequence diversity.

### Additional umbrellas sample the projected bins but leave weights concentrated

Adding four 15 ps relay histories to the 204-history fit increases the
s = 0.7625 bin count from 1,563 to 1,577. The Kish weight ESS falls from
3.76 to 1.31. A new configuration at s = 0.77374 in the same bin accounts for
87.3% of its weight. The 208-history BGP maximum remains 26.24 kcal/mol.
The newly sampled configuration lies in a joint-coordinate tail of the
added umbrellas. This bin requires more support from independent histories.

In the direct-seeded analysis, three targeted 15 ps histories contribute
120 post-discard peak-bin frames in addition to the original fifteen.
All three settle with HG1 nearest the leaving nitrogen. The conditional
66-history peak is 52.93 kcal/mol, and weight ESS falls from 10.38 to 3.07.
The two largest contributions are original frames in different proton
coordinate regions. A restraint centered between them can populate the
projected bin while leaving the high-weight regions poorly sampled.
The relay and direct points retain their respective BGP and hard projections
and should be interpreted within those definitions.

None of 4,000 saved production configurations from the two retained-product
and two removed-product 50 ps hydration replicas has a near-attack water
with a qualifying base interaction. This local comparison motivates
examining alternative acylenzyme conformations and solvent access.


In the relay BGP projection, the sharp early rise spans 4.132 to
11.827 kcal/mol between s = 0.2875 and 0.3125 in the 208-history point fit.
Weight ESS is 89.8 and 144.5, respectively. The corresponding conditional
intervals from the separate 204-history fit are 3.931–4.328 and
11.568–12.044 kcal/mol. The point stability after adding late-region
histories and the narrow resampling intervals quantify reproducibility
within the sampled states. The first bin after the rise has a history-weight
ESS of 2.02 when the weights are summed by trajectory before computing ESS.
One trajectory provides 68.5% of the bin weight. Independent runs from
Thr233 OG1- and N-terminal N-protonated starts at the same umbrella center
will test whether the two starting populations yield concordant joint
distributions. The late region around s = 0.7625 has a frame-weight ESS of
1.31 and is sensitive to individual configurations. [R65]

### Direct-route sampling at 100 ps per original window

The 63-window MBAR fit estimated a projected maximum of 52.001 kcal/mol
at s=0.4125, with 16 frames and a weight ESS of 11.38 in that bin. An
independent 67-history fit included four qualified targeted trajectories
and used the same once-only 5 ps discard per history. The projected maximum
was 51.446 kcal/mol in the same bin, with 270 frames and a weight ESS of
42.70. Its neighboring bins at s=0.3875 and 0.4375 had weight ESS values of
2.77 and 4.13. The largest frame weights were 59.7% and 46.8% of their bin
totals. The added histories improve peak-bin support, but equilibration and
adjacent-bin support remain unresolved. Conditional uncertainty estimates for
both fits were pending at this checkpoint.
