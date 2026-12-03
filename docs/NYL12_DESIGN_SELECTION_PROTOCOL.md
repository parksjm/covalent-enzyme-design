# Reproducible Nyl12 design prioritization

Adopted 1 December 2026. This prospective structural-screening protocol selects
experimental hypotheses; its ranks are not predicted catalytic efficiencies.
The initial audit covers the original 48-design, two-seed tail/L235 cohort plus
matched WT, not every historical campaign. Extend the same schema and rules to
the separately versioned 314-position pilot when its results are complete.

## Inputs and units of analysis

Freeze `metrics_authoritative.json`, the common-parent catalytic RMSD table,
and the selection configuration with SHA-256 identities before ranking. Consume
the coherent JSON tables rather than independently refreshing CSVs during a run.
Retain the native PAE/confidence provenance and exact score implementation,
normalization and direction. A native confidence score cannot be recalculated
or reassigned to Amber coordinates merely because geometry was relaxed.

The experimental unit is a unique precursor sequence. Prediction seeds are
matched computational replicates; four active sites within one tetramer are
nested observations, not four independent experiments. Never treat native,
pre-relaxation and post-relaxation rows as independent replicates. Report counts
and ranges across seeds; two seeds do not justify precise population intervals.
Identical sequences with different IDs must be identified before nomination.

## Mandatory checks and explicit missingness

1. Verify sequence identity, allowed mask, protected residues and four-copy ties
   against the exact approved generation profile. Mutable-position permissions
   are not mutation counts. Unverified protection remains an unresolved gate.
2. Require native chemical/stereochemical QC, accepted Amber chemical inventory,
   preserved assembly and the declared relaxation convergence. Retain failed,
   quarantined, cutoff-skipped and incomplete cases with specific reasons.
3. Require all four physical active sites and the complete matched WT seed set.
   A missing or rejected seed cannot be silently omitted to improve a mean.
4. Missing metrics are unavailable evidence, never zero. Scores from different
   ipSAE2 versions, normalizations, molecule groups or directions cannot be pooled
   without explicit qualification. Keep the current protein-aligned contact-chain
   union score distinct from reverse-direction and protein-interface scores.

These are model-quality checks, not evidence of precursor maturation or enzyme
activity. Mature-chain predictions cannot establish autocatalytic cleavage.

## Catalytic geometry across all four sites

Evaluate every chemically valid substrate amide in every binding register and
ligand assignment using the registered positive-phi Tier A/B definitions. Select
the best qualifying tier at each physical site, with deterministic distance and
atom-identity tie breaking. A nearest-distance-only diagnostic can miss a valid
amide and must not determine the shortlist. Retain the selected atom IDs,
register/product hypothesis, distances, attack angle and signed phi in details.
No contact restraints or L4-to-two-L2 assumption is introduced by this analysis.

Report native and relaxed A and A/B counts separately, each between zero and
four per seed. A pose-recovery screen requires at least one positive-phi A/B
site in each seed. Three or more A/B sites in each seed is a preferred
**operational triage category**, not a proven catalytic requirement. WT-like
site recovery is a descriptive comparison with matched WT, not an activity claim.
Large relaxation-dependent gains and inconsistent seeds are review flags.

## Rank without an arbitrary composite score

For complete pose-recovering designs with comparable available evidence,
calculate successive nondominated (Pareto) fronts using:

- Larger worst-seed A/B-site count and worst-seed A-site count.
- Smaller worst-seed median catalytic heavy-atom RMSD after whole-protein
  backbone alignment to the same maximum-bin TS parent for WT and every design.
  Treat chemically equivalent atoms consistently; independent catalytic-site
  fitting is a secondary diagnostic because it removes placement errors.
- Larger worst-seed mean native protein-aligned PA6/contact-chain-union ipSAE2,
  using all four uniquely identified native ligands.
- Larger worst-seed native protein ipTM.

A design dominates another only when it is no worse on every stated objective
and better on at least one. Retain complete objective values and deterministic
within-front ordering; a numerical rank within a frontier is not a measured
activity difference. No uncalibrated weighted sum or universal ligand-confidence
cutoff is used. PA6 is flexible and outside the comfortable predictor domain;
low PA6 pLDDT alone is not a rejection criterion.

Report whole-backbone RMSD and both directional alpha/alpha ipTM and ipSAE2
separately. A permutation-invariant summary over the same six alpha pairs can
help compare assemblies, but neither label-dependent pair matching nor selecting
only the strongest interface establishes better oligomerization. Native and
post-Amber assembly checks remain essential. Lower whole-backbone RMSD is not
universally better when flexibility is part of the design objective.

## Select a diverse experimental panel

Generate provisional panels of 12, 24 and 48 designs, with WT and assay controls
listed separately. Traverse eligible Pareto fronts in order; within each front,
prefer distinct sequences by a deterministic farthest-first Hamming-distance
selection using the private canonical precursor sequences. Preserve the initial
structural ranking and pairwise sequence distances in the selection audit.
Without sequence evidence, label panel diversity unchecked rather than claiming
independent design coverage. Do not fill a requested panel with failed or
incomplete designs; report the shortfall. Final nomination remains a PI decision.

An efficient first round is 12 diverse designs plus WT and appropriate known-
active/negative controls; expand toward 24–48 only if the computational and
experimental budgets support it. Record the panel version before experimental
outcomes are known. Avoid selecting many nearly identical variants merely
because they share the best static score. Keep mask/source-parent coverage
visible, without claiming that unequal cohort sizes demonstrate a mask effect.

Before nomination, manually inspect representative models and sequence audits.
If resources permit, run matched independent MD for only a few leading designs
and WT; analyze catalytic-pose persistence and assembly with a separately
scripted protocol. MD is corroboration, not a guaranteed activity predictor.
QM/MM PMFs are optional before experimental testing and can later explain an
observed improvement. Matched supported WT/design calculations are required
before claiming a computed barrier reduction.

For the assays, check expression, solubility and autocatalytic maturation as well
as hydrolysis. Prefer purified WT plus a few leads for mechanistic comparison.
The lysate/MS assay is noisy and sees only products with standards; retain the
K59E discordance and avoid equating modeled register with product specificity.
Primary-amine release can complement product-resolved MS under validated assay
conditions. No static model proves improved expression, cleavage or turnover.

## Executable report and current result

The first qualified report is
`analysis/nyl12_design_ranking_20261130/run04/shortlist.csv` (12 columns).
`ranked.csv` retains the full sequence-level metrics; `rejections.csv` explains
all unranked sequences; `case_details.csv` and `site_details.csv` support audits.
`ranking_authoritative.json` contains the frozen configuration, input/receipt/
source hashes, exact private-sequence hashes and panel selection evidence.
No sequence strings are published by the ranking tool.

From `/data/jpc/covalent-enzyme-design`, reproduce into a **new** output directory:

```bash
PYTHONPATH=src uv run python scripts/rank_nyl12_sequences.py \
  --input analysis/nyl12_design_ranking_20261130/run04/frozen_inputs/metrics_authoritative.json \
  --catalytic-rmsd analysis/nyl12_design_ranking_20261130/run04/frozen_inputs/catalytic_RMSD_all_parents.csv \
  --acceptance-report design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json \
  --sequence-pool design/nyl12_tail_pilot_20261129/generation_run01/deduplicated_pool.json \
  --generation-manifest design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json \
  --output analysis/nyl12_design_ranking_20261130/reproduction_01
```

Current scope: 48 designs, 98 planned seed cases including WT, 90 accepted
Amber endpoints. Six designs recover at least one A/B site in each of two
seeds. Of the remaining42,37 have complete evidence but fail the paired-pose
screen; five have failed/incomplete prediction or QC evidence. All48 design
sequences pass the explicit profile/fixed-site/four-copy audit. Only six are
therefore returned in each requested12/24/48 panel. These are provisional
structural candidates, not six demonstrated activity improvements.

The first Pareto front contains aliases ending28 (v228/T9fix/L235var),11
(v227/T9fix/L235fix), and44 (v237/T9var/L235var). Front2 contains43,31,47.
Worst-seed A/B counts are respectively4,4,3,3,2,1, versus WT4. Exact diversity
ordering is28,44,11,47,31,43. This ordering respects the fronts and is not an
activity prediction. Models28/11 show WT-like minimized site recovery, whereas
native ligand confidence remains lower than WT. Prefer these for closer
inspection and bounded matched dynamic follow-up; do not nominate12–48 solely
on the present result. Fold the new core314 results into the same qualified
metric contract before selecting a larger panel.

The script accepts this qualified native-score schema; it is not a generic
adapter for arbitrary ipSAE2 defaults or predictors. A new cohort must supply
comparable source-bound contact-chain-union scores and explicit native/Amber
acceptance evidence. Existing core314 automation independently writes its
geometric ranking after the native/Amber/assembly canary and final collection;
that geometric report must not be presented as a complete cross-cohort Pareto
comparison until the confidence and sequence evidence contracts match.

### First-panel sufficiency, 3 December 2026

The 312-design ranking includes 297 complete pairs and 31 designs with at
least three positive-phi A/B sites in both seeds. Eleven designs are AAAA
in both seeds. The 96-sequence continuation has 192 accepted model cases,
17 individual AAAA models and zero paired AAAA designs. Use this difference
between single-seed and paired yield to judge future generation strategies.

For the first 12-variant panel, start with the set having at least three
positive-phi A/B sites in each seed. Require verified protection, native
stereochemistry and assembly, accepted Amber endpoints, and interpretable
matched WT comparisons. Review the worst seed, all four binding registers,
catalytic RMSD and interface confidence before picking a sequence-diverse
subset. Compare both directed ipSAE2 scores for alpha/alpha, alpha/beta and
protein/ligand contacts, and prioritize consistent geometry and intact
interfaces over small confidence-score differences. Inspect maturation-risk
substitutions around the precursor cleavage site. Keep both 2+2 and 3+1
registers represented when supported. Include WT and assay controls separately.

An adequate pool for a 12-variant pilot means 12 distinct, visually reviewed
candidates with documented gates and reserves for preparation failures.
A 24–48-variant panel needs a correspondingly larger reviewed pool. Include
soluble expression, precursor processing and PA6 product assays before
interpreting apparent activity differences. Current geometric counts justify
triaging the existing pool. They do not establish that 12 sequences have
passed manual nomination review or that another identical batch will
increase the paired high-quality yield.
