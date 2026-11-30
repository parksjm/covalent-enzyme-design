# Tail/L235 overnight pilot: 29–30 November 2026

The PI authorized mask qualification and an 8–9-hour LigandMPNN/Boltz/Amber
pilot with WT controls, using available GPUs while preserving relay US.
JSON releases and native process/scientific receipts supersede this status note.

## Finite cohort and schedule

- Four generation masks: control101, release221–229, releaseL235, releaseboth.
- Two existing reaction-state parents: actual maximum-bin parent and later
  tetrahedral-like shoulder. No RFD3 or new reaction-path calculation.
- Six raw samples per mask/parent at temperature 0.1: **48 raw, 48 unique**
  genotypes passed fixed-position and four-copy sequence-tie checks.
- WT plus 48 designs, two fresh matched prediction seeds 2026113003/3004:
  **98-model ceiling**. Balanced rounds preserve comparisons when the clock
  prevents completing the full ceiling. This is a budget, not a completion ETA.
- Stop new prediction launches at **30 November 06:20 EST /11:20 UTC**.
  Bound preparation work to the same launch cutoff; drain active stages by
  **07:20 EST /12:20 UTC** for remote GPU engines. Output transfer and
  postprocessing may drain until 07:24:30 EST; the CPU-only final report may
  finish by 07:30 EST.
  Completed work and partial/failure evidence are preserved; no silent retries.

## Qualification and interpretation

Actual trained LigandMPNN parser/model forwards passed all eight mask/parent
conditions. The mutable/fixed row counts over four copies were 908/404,
944/368, 912/400 and 948/364 for control/tail/L235/combined, respectively.
Both ligand and fixed-sidechain context were enabled. The actual reactive
A/E copy drives the tied logits; the other three parent sites lack PA6.
Historical protection constants and the earlier 24-sequence pool are unchanged.

Generation masks change fixed-sidechain visibility and NLL denominators.
Cross-scoring therefore uses a common 237-position union context mask for
every genotype and WT across three reaction-state parents and E–S. Common 227
and 237 NLLs are reported, with profile-specific projections secondary. Scores
are sequence/context diagnostics, not activation energies or activity estimates.
The scoring job releases GPU0 explicitly before its prediction worker starts.

All 24 genotypes from the L235-enabled arms retained Leu235. This records a
model preference under the current sampling conditions; it cannot establish
the effect of an actual L235 substitution. Do not silently force a mutation or
describe the arm as a tested Leu235 mutant series. Tail substitutions and
all actual released-position realizations are recorded separately.

## Hardware and exact methods

Violet's two 48 GB Ada GPUs use the previously qualified **official upstream
Boltz 2.2.1** environment, not the historical Pixi Lightning fork. Four unguided
PA6 L4 molecules and eight mature protein chains are retained. Native settings:
physicality potentials, no_kernels, three recycles, 200 steps, one sample per
seed, step_scale 1.5. Exact WT server MSAs are reused after identity/settings
verification; new designs use native ColabFold-server preparation, at most two
concurrent preparations. No structural features or coordinates are reused from
an older prediction. This cohort falls within the PI's server-size allowance.

NVML monitoring fails after kernel/userspace patch mismatches on both hosts.
No drivers were updated or workstation rebooted. Physical UUID/kernel mapping,
device holders and actual CUDA memory/allocation were checked using the exact
qualified environments. Both Violet predictor GPUs and both Azalea 96 GB GPUs
passed. Probes and source/runtime identities are retained in `resource_audit/`.

Amber preparation and postprocessing use the validated Violet environment;
only the prepared native minimization is transported to Azalea. The exact
validated Blackwell SPFP executable/hash and environment are pinned. Inputs
are transferred/verified, per-case Azalea tmux runs use relative native filenames,
and returned outputs are hashed before scientific postprocessing. The same
ff19SB/RESP–GAFF2, neutral Thr233-NH2, ASP272/ASP274 and mutation-dependent
charge/ion audit applies to every case. The hardware compatibility WT completed
with RMS gradient 0.048571; fresh prediction controls have separate outcomes.

## Automatic scientific comparisons

Every case retains native chemistry/stereochemistry/assembly QC before Amber.
Rejected inputs are quarantined; a process exit alone is not a geometry pass.
Amber force convergence, endpoint chemistry/assembly and geometric Tier are
separate. Scoring failure must not discard independently valid Amber evidence.

The final collector includes:

- Native-only ipSAE2 with matched native PAE/token/CIF identity and both score
  directions/groups; no fictitious postrelaxation confidence.
- Backbone and catalytic heavy-atom RMSDs, every site, all original parents,
  explicit source-parent lineage, proper rotations and equivalent atom checks.
- All 48 site–ligand–amide combinations per model before and after Amber,
  positive-phi Tier A/B assignment and exact failed-criterion diagnostics.
- Profile/parent/seed and realized-mutation metadata, process failures,
  cutoff-skipped cases and missing comparisons without fabricated results.
- Biological-numbered inspection models and portable PyMOL views.

No new MD, QM/MM or experimental activity claim follows automatically. These
tail designs need precursor-processing checks before experimental interpretation;
mature-chain predictions do not demonstrate preserved self-processing.

## On-disk entry points

Campaign: `design/nyl12_tail_pilot_20261129/`.

- `generation_handoff01.json`: accepted native qualification/pool/receipt hashes.
- `generation_run01/`: 48-genotype pool, realized substitutions, scoring artifacts.
- `upstream/`: frozen finite cohort, server-cache/prediction workers, per-case
  native assessments and explicit quarantine/stop records.
- `remote_qualification_attempt03/native_acceptance.json`: native Blackwell proof.
- `remote_options_release01.json`, `gpu_runtime_by_uuid_release01.json`:
  explicit immutable transport/host guard contracts.
- `downstream/`: frozen callbacks, finite controller plan/state and aggregate
  metrics/inspection publication. Read the newest accepted release marker;
  preparation/debug attempts are retained and never presented as completions.

## Morning checkpoint without an LLM

Run from the repository root:

```bash
uv run python scripts/summarize_tail_pilot.py --output /tmp/tail_pilot_status.json
```

This reads receipts; it does not submit work. It reports stage/arm counts,
WT native/Amber proof paths, missing results, observed geometry and the final
metrics location without emitting amino-acid sequences. The actual live tmux
controllers are `nyl12_tail_upstream98_v2_20261130` and
`nyl12_tail_downstream98_score03_20261130`; their accepted releases are
`upstream/cohort_release02.json` and `downstream/release03/plan.json`.
The scoring continuation adopts all accepted and running Amber work from
`downstream/release02`; no native predictions or Amber calculations are repeated.
Native ipSAE2 consumes the original upstream prediction receipt. The failed
release02 scoring jobs remain evidence of the corrected receipt handoff.
The previous upstream controller was deliberately stopped after its native
children finished; that exit is an orchestration change, not an OOM or
prediction failure. All source releases and original failure evidence remain.

## First fresh WT end-to-end control

Both new WT controls completed Amber force convergence and passed endpoint
chemistry and assembly checks. RMS gradients are 0.048863 and 0.046086,
respectively. Both relaxed controls have positive-phi Tier A/B geometry at
all four sites; the corresponding native predictions had three and zero.
These are geometric controls, not activity predictions. No MD was launched.
The authoritative receipts are under
`downstream/release02/amber/WT_seed_2026113003/` and
`downstream/release02/amber/WT_seed_2026113004/`.

The first native ipSAE2 attempt used an Amber-adapter receipt in place of the
original prediction receipt and failed explicitly on the missing `actual_seed`
field. Its logs are retained. The scoring-only correction uses original native
prediction evidence; accepted minimizations were preserved and not rerun.
The corrected native WT seed 2026113004 score completed at 04:34 UTC.
Its original confidence evidence and score hash are recorded in
`downstream/release03/first_corrected_native_score_checkpoint.json`.
The public [launch checkpoint](../analysis/nyl12_tail_pilot_launch_20261129.json)
contains numerical stage/arm counts without candidate sequences.
