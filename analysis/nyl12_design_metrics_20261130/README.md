# Unified existing Nyl12 design metrics

Observed 30 November 2026. Source: complete original tail98 release04 report
(20:30 UTC), with 90 accepted Amber endpoints and 91 produced native cases
including one native rejection. Seven cutoff-skipped/unproduced predictions and one native rejection
remain explicit among 98 cases. Separate fullctl/core campaigns are outside this table.

- **Primary master: `all_metrics_by_site.csv`** joins every case-level field to
  each case/site/stage row, including per-site geometry and native score context.
  Native confidence columns describe native coordinates even on an Amber row;
  `confidence_coordinate_stage=native_only` records this explicitly.
- `cases_wide.csv`: one case per prediction seed; permission mask, actual changes,
  parent, native confidence, source-parent and all-reference backbone RMSD,
  native protein AA and group–ligand confidence where scored.
- `sites_by_stage.csv`: 98×4×3 native/canonical-before/Amber-relaxed rows.
  Positive-phi assignment is labelled separately from nearest-distance diagnostics.
  Canonical-before has only available source rows; missing cells are explicit.
- `all_amide_assignments.csv`: every retained source amide/site/ligand measurement,
  preserving all registers and stage. Registers are product hypotheses.
- `backbone_RMSD_all_parents.csv`, `catalytic_RMSD_all_parents.csv`: all90 completed
  endpoints against all three reference parents, before and after minimization.
- `native_group_ligand_scores.csv`, `native_protein_alpha_pairs.csv`: full native
  directional score sidecars; their coordinates/PAE are source-hashed. No native
  confidence is assigned to Amber coordinates. Current new scores cover best10;
  remaining native scoring is a separately recorded bounded batch.
- `metrics_authoritative.json`, `schema.json`: authoritative table payloads,
  observation time, source hashes, keys, units and limitations.

`not_available` and `pending_native_score_batch` mean missing evidence, never zero.
WT has no generation parent; its reference RMSDs are explicitly named. Mutable
positions count permissions; actual substitutions count observed sequence changes.
These are structural-quality metrics and do not establish affinity, maturation,
activity or a matched computed barrier improvement over WT.

Rebuild after the full native score batch completes:

```bash
uv run python scripts/compile_nyl12_design_metrics.py --native-score-directory PATH_TO_COMPLETED_NATIVE_SCORE_DIRECTORY
```

Automatic updates run for at most4h in tmux `nyl12_score_first_release_20261130`
using frozen `refresh_source02` scripts and `refresh_job02/status.json`.
Only completed progress checkpoints with matching JSON hashes are consumed.
Accepted native per-case score JSONs replace best10 records as they arrive.
Each output file is atomically replaced; `metrics_authoritative.json` is the
coherent authoritative table set. `refresh_source02/refresh_status.json` records
coverage and terminal/deadline state. Mutation lists and sequences are excluded.

`score_first_release_status.json` records the authorized automatic gate: only
after all90 scoring cases and the refreshed master pass native provenance and
540 AA-row checks can the exact stopped childless core dispatcher PID1741416
resume after owner/argv/startticks revalidation. The original pilot deadline
is unchanged. On scoring failure or4h watcher expiry the dispatcher remains held.
Earlier refresh01 is retained as superseded, including its process records.
