# Automatic finite design pipeline

**30 November protein–substrate scoring correction:** each native PA6 is now
scored against the union of all full protein chains having any heavy-atom
contact≤5Å. Separate8Å membership and fixed all-eight-chain controls are
retained, along with individual-chain and alpha/beta pair scores. Actual
union ipSAE2 is computed, not an average of pair scores. Both directions,
selected-chain membership, n0/d0 and winning frame are retained. All six
alpha/alpha native ipTM and ipSAE2 pairs are explicit. These are native PAE
confidence measures, not scores recomputed on Amber coordinates or affinities.
The latest source explicitly uses protein-min-d0=1Å for historical parity.

The primary joined CSV is
`analysis/nyl12_design_metrics_20261130/all_metrics_by_site.csv` (original
48-design+WT pilot,98 planned predictions,90 accepted Amber endpoints).
It joins case-level data and per-site/per-stage geometry; interface-grain
companion tables retain all native groups and pairs. Missing scores remain
pending rather than zero. A bounded zero-LLM refresh fills the remaining
native scores. New dispatch is held until full90 qualification and master
refresh complete; only the exact verified idle core dispatcher may resume.
No new sequence generation was run for this correction. See
[the exact user generation command](NYL12_DESIGN_COMMANDS.md).


**30 November qualified continuation:** the remaining 51 native-QC-passing
models and the new 314-versus 237-variable-position comparison use persistent,
source-pinned queues through native QC, Amber, native ipSAE2, all 48 geometry,
all-parent RMSD and geometric ranking. Both actual canaries completed these
stages; valid zero-Tier results were reported as geometric negatives and still
qualified execution. Paired force/chemistry/assembly-accepted models rank before
singletons; ordering then uses minimum and total positive-phi A/B sites across
seeds, with deterministic ties. Confidence and RMSD are descriptive independent
columns, not an uncalibrated weighted activity score. Cutoff finalization emits
an explicit partial snapshot, preserving the original records. MD validation is
a [separate procedure](DESIGNS_MD_COMPARISON.md) and is never submitted here.

Protein assembly confidence is evaluated separately from PA6 binding geometry.
Native protein–protein ipTM and ipSAE2 are compared with matched WT for each
of the four alpha/beta protomers and all six interprotomer pairs, retaining raw
directional scores and their chain mappings. A global score that mixes protein
and ligand interfaces cannot substitute for this comparison. Interprotomer
ipSAE2 uses the native grouped-protomer calculation; its ipTM table retains the
constituent native chain-pair components and labels their arithmetic mean
explicitly. That mean is not a newly calculated grouped ipTM score. Before/after Amber
protein contact matrices provide complementary structural evidence; the native
PAE is not reassigned to relaxed coordinates. Agreement across prediction seeds
supports the modeled assembly, while expression, oligomerization and precursor
maturation remain experimental checks. These descriptive signals do not create
an uncalibrated composite activity score or a new arbitrary acceptance cutoff.
Current alpha/beta pairing is verified, but interprotomer confidence labels have
not been registered to WT by a global identical-protomer permutation. Per-label
WT differences can therefore compare different spatial contact classes. Inspect
actual contact maps and contacting-interface score distributions; retain both
native directions. See the [mapping interpretation](../analysis/nyl12_assembly_confidence_20261130/INTERPRETATION.md).

Observation: 29 November 2026. JSON plans, worker receipts and watcher state supersede this operational description.

## Stable commands

Run from `/data/jpc/covalent-enzyme-design` using `uv`:

```bash
uv run python scripts/prepare_design_pipeline.py --spec /absolute/spec.json --output /absolute/plan.json
uv run python scripts/run_design_pipeline.py PLAN --plan /absolute/plan.json --output /absolute/state
uv run python scripts/run_design_pipeline.py RUN --plan /absolute/plan.json --output /absolute/state
uv run python scripts/run_design_pipeline.py WATCH --plan /absolute/plan.json --output /absolute/state
```

PREPARE writes a new source-pinned plan without launching jobs. PLAN validates the exact approved finite cohort, source/input hashes, every required stage and explicit success checks. RUN advances ready stages once; WATCH repeats within the declared wall-time budget. `state.json` is authoritative. Operational messages use logging; CLI JSON is machine-readable.

The upstream LigandMPNN generation/selection workflow supplies a frozen approved cohort and stage receipts or exact qualified launch commands. Selection must approve exactly the declared case IDs. A new sequence cohort, new sampling or new MSA submission needs its own authorization; this constructor does not infer it. Approved standard workflows can provide upstream commands before prediction so downstream steps proceed automatically when the native receipts arrive.

## Execution and acceptance

Each case contains all eleven stages:

1. LigandMPNN generation or adoption of a qualified generation receipt.
2. Exact finite sequence-selection approval, protection and sequence-tie evidence.
3. Approved Boltz input/MSA preparation.
4. Native Boltz prediction with source-pinned settings.
5. Native physical QC with an explicit `accepted=true` gate.
6. Canonicalization and Amber topology preparation.
7. Matched Amber minimization.
8. Endpoint physical, chemistry and independent force results.
9. ipSAE2 from native coordinates, tokenizer mapping and native PAE.
10. Full before/after, four-site, all-amide positive-phi metrics.
11. Canonical inspection package and terminal report.

The future constructor emits actual downstream commands: the generic Amber helper's `prepare` and `run`, the qualified `native_case.py` scorer and the qualified `final_metrics.py` collector. The resolver pins newly completed native inputs into an immutable resolved config after native QC. Both preparation and minimization consume that resolved config. Scientific commands use the existing tmux launcher, explicit thread settings, per-stage GNU timeouts and retained scripts/logs/hashes. Amber submissions are serialized by their assigned physical GPU UUID within the cohort; the worker also rejects another compute client.

Scoring depends on native QC and can finish while Amber runs. Its PAE/confidence remain attributed to the native prediction. Amber never receives invented postrelaxation PAE. The shared collector starts once after every cohort endpoint and scoring stage is terminal. An explicit terminal-case manifest makes missing outputs from failed cases reportable rather than an indefinite wait.

A process failure is separate from a scientific result. Native chemical or physical rejection blocks Amber. Endpoint chemical retention, assembly acceptance, force convergence and positive-phi Tier remain separate receipt fields. An unconverged endpoint is retained as diagnostic evidence without a silent retry. Zero Tier-A/B sites still produce a completed report. A terminal report may say `completed_with_failures`; this is an explicit outcome rather than a replacement method or activity claim. Invalid native structures and failed attempts remain on disk.

## Resume and source freeze

Completed receipts and their output hashes are rechecked. A changed plan requires a new state directory. Submission is recorded before launch; a restarted watcher never resubmits a stage marked submitted. Workers ending without their required receipt become explicit failures when their process status is available. Receipt-only stages adopt independently running workers without duplicate jobs. Terminal failures are preserved and require a new declared attempt to retry.

Freeze the script, imported modules, plan and input/source manifests before launching a persistent watcher. Use `scripts/run_nyl12_job.py` or `jobs.launch_job` so the environment, script, start/end times, status and logs are retained. Stop only a verified watcher when changing its release. Do not modify the source-pinned scientific release or unrelated US workers.

## Current six-model continuation

Campaign: `design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/six_model_controls_20261129`.

The exact cohort is WT, relay20261129_04 and relay20261129_22, each with seeds 2026113001 and 2026113002. The continuation submits zero new sequences, MSAs, predictions, Amber minimizations or MD jobs; it adopts the existing approved workers. The historical prediction release's Amber hold is preserved; the newer Amber release records the PI's followthrough authorization.

All six native scores and Amber endpoints are now complete. The final
collector is `scoring_and_metrics_20261129/collector_job03/status.json`
(exit 0), using frozen collector release03 and the corrected portable camera.
`automatic_pipeline_20261129/watch_release03/plan.json` and
`watch_state03/state.json` record the final receipt-only completion replay;
`final_completion.json` records its stage count. Earlier watcher releases
remain diagnostic evidence. No recurring watcher is needed for a completed
cohort. The viewer initially enables only WT seed3001 after relaxation;
the other models and 72 protein-defined active-site camera scenes are
available without overlaying all assemblies. All 99 transferred manifest
entries were verified using the production rsync filters.

The preceding persistent receipt watcher was tmux `six_design_pipeline_watch_v2_20261129`.
Under `automatic_pipeline_20261129`, its immutable release is `watch_release02`,
launcher record is `watch_job02/status.json`, log is `watch_job02/job.log`, and
authoritative state is `watch_state02/state.json`. Its plan and source manifest
are frozen inside `watch_release02`. Release01 and its false-negative state
remain evidence: a completed topology-preparation receipt was mistakenly
treated as a failed minimization. The corrected explicit pending-stage matcher
was regression-tested through preparation, running minimization and completed
minimization. Unknown stages and failed native status still fail. The corrected
real six-case replay adopted accepted endpoints without repeating calculations.
Earlier state directories remain historical observations. The watcher has a
48-hour budget and 60-second interval with one-thread numerical environments.
Current native Amber and metric workers remain independently owned.

The final collector publishes `scoring_and_metrics_20261129/inspection/` only
after terminal results, with biological Thr233 numbering, reversible mapping,
native CIFs, before/after PDBs, full tables, portable relative PyMOL loaders and
`MANIFEST.sha256`. The laptop pull includes this curated bundle and verifies
every listed checksum. Large topologies, trajectories and PAE arrays are not
needed for inspection. Native confidence remains assigned to the original
structure; no postrelaxation ipSAE2 is fabricated from an old PAE.

## Implementation and verification

The orchestration modules are `design_pipeline.py`, `design_pipeline_manifest.py` and `design_pipeline_builder.py` under `src/nyl12_covalent`. Entry points are `scripts/run_design_pipeline.py`, `scripts/prepare_design_pipeline.py` and `scripts/run_design_pipeline_case.py`. The per-case Amber callback is `src/nyl12_covalent/design_postprediction_amber.py`; scorer/collector scripts remain in their qualified, source-hashed campaign release.

`tests/test_design_pipeline.py` exercises stage order, real receipt/subprocess I/O, source/artifact identity, native-QC blocking, failure-isolated scoring, duplicate prevention, time budgets, tmux envelopes, worker failures and reporting with zero passing geometric filters. `tests/test_design_pipeline_builder.py` verifies concrete commands, explicit budgets, source pins and the resolved-native-config prepare/run handoff. Expensive external engines are not launched by these tests. The current native six-case campaign separately provides real canonicalization, Amber, scoring and inspection evidence. Focused orchestration coverage exceeds 90%; the callback/scoring modules have their own focused tests and native acceptance records.
