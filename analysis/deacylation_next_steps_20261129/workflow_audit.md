# Workflow/handoff audit — 29 November 2026

Bounded local reads only; no historical-output scan, remote contact, job launch,
dependency or implementation change. Existing files and running releases preserved.

## Main finding

A 10× interaction reduction is plausible by removing routine GPT monitoring;
it is a target to measure, not an established savings figure. The core already
exists: `scripts/nyl12_status.sh`, `scripts/report_nyl12_milestones.py`,
`src/nyl12_covalent/study_milestones.py`, and the authoritative observation/
acceptance pointers in `configs/nyl12_continuation_20261129_release02.json`.
The watcher journals a complete deterministic evaluation, hashes selected evidence,
detects stale/failed records, and deduplicates notification events without LLM calls.

## Smallest useful consolidation

1. Replace the initial section of `docs/NYL12_EXECUTION_PLAN.md` with one <=120-line
   entrypoint/current-state view (or generate it); keep detailed protocol sections
   as linked reference material. Include status command, last observation time,
   decision queue, release limits and exactly which JSON plan is authoritative.
   Do not create competing CURRENT_STATE/START_HERE/resume documents.
2. Extend the *next version* of the continuation JSON into the one active-work
   registry: source host/path, parent history/run, protocol/source digest,
   approval receipt, process state, scientific acceptance, and next gate. Existing
   domain source JSON remains evidence, not duplicate editable status. Render
   Markdown/CSV from this registry. Do not mutate the running pinned release02.
3. Keep code (`src/scripts/tests`), operational docs, immutable run data
   (`qmmm/design/analysis`) and publication/export artifacts as logical layers.
   Consolidate discovery and selective handoff exports, not physical run trees.
   Index immutable historical runs in place; retain failures and negative results.
   Build a bounded checksum index of manifest-listed inputs/acceptance artifacts
   first; checksum large trajectories only for planned transfer/checkpoint needs.

## Concrete gaps found

- `docs/CURRENT_JOBS.md` first summary says six-model predictions remain gated,
  while its later 17:25 update and execution plan say approved/running. This is
  direct evidence that repeated prose state is already drifting.
- The current JSON milestone plan covers relay/direct/hydration/design scoring,
  but has no six-model prediction-QC milestone or expanded-QM deacylation gate.
  Add these to a new qualified release when actual evidence contracts exist.
- `docs/nyl12_qmmm_pathway_registry.md` is a hypothesis/decision register with
  historical state; do not treat its opening table as live execution status.
- `scripts/inventory_covalent_pipeline.py` already demonstrates allowlisted hashes
  and source bundles, but its hardcoded older extraction list is not a live
  multi-host registry. Reuse its pattern rather than claiming that gap is solved.

## Automation and bounded model use

Automate collection, native process/geometry validation, fixed-protocol analyses,
source verification, tables and event routing. Keep mechanism interpretation,
proton inventories, new coordinates/Hamiltonians, acceptance-policy changes,
resource release and candidate promotion with PI/lead review. Use one short
review per new failure or decision: “Read latest.json and the active plan; address
only changed evidence and pending gates; retrieve at most the cited decision
artifacts; preserve protocols/jobs; return decision, evidence and next gate.”
For routine implementation use a scoped prompt with inputs/output/checks and
no full history; use existing scientific-tmux skill for actual persistent jobs.
Do not introduce a RAG/model platform to avoid these small indexing changes.

## Two AGENTS amendments

- Keep global AGENTS short: universal chemistry/provenance/safety requirements
  plus one current entrypoint; move campaign-specific protocol detail to linked
  scoped instructions, loaded only for the affected task. Preserve every rule.
- Explicitly allow one intent/outcome pair per bounded declared read/analysis
  batch, with exact command manifest, failures, hashes and rollback. Every action
  stays represented; avoid one model round trip per shell primitive. Separate
  independently gated mutations and stop on journal failure.

Pinned-source cost: any reporter/plan edit invalidates the running hash contract.
Use an explicit new release, fresh output/event ledger and dry-run parity check;
prime known events before replacing the watcher. Source verification is valuable;
repeatedly rebuilding pinned releases for prose changes is avoidable.

Verification: read-only contract inspection and targeted artifact discovery;
no tests required for this audit note. No claim of all-host completeness.
