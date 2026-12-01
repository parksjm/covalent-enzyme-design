# Relay checkpoint

Observed 2026-12-01T03:11:28.319590+00:00. Authoritative native JSON: `status.json`.

All12 original continuations completed30ps with3 accepted appended5ps blocks each and exit0; watcher completed0. Azalea6 repaired late histories and Verbena12 expanded histories remain active. No native process was signalled.

Release02 collector/CI failed on a schema mismatch; the unchanged accepted proof records two coordinate identities. New frozen367-file release03 requires both, verifies every retained evidence hash, and is running global MBAR at continuation20ps. Exact192/200-refit CI and manifest-only return03 are persistent queued jobs. New plot has not completed at this observation; do not claim regeneration complete. Latest accepted174/151200 profile remains26.188kcal/mol, conditional95%25.872–26.548. No physical activation-barrier or convergence claim.

Reproduce: `ssh -i /home/jpc/.ssh/id_ed25519_aster -o IdentitiesOnly=yes azalea`; inspect `/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/expanded_joint_collection_20261130/release03/collector_job/run.sh`, `ci_job/run.sh`, `source_pins.json`, `actions.jsonl`. Exact executable/environment/commands are retained in job/status.json and run.sh; no running source is edited.

Tests:3actual-proof cases pass on Azalea;17contract cases pass in validation03; Ruffpasses. Formalcoverage unmeasured. Failed bootstrap/test attempts retained in journal. Rollback: preserve all attempts; stop only explicitly verified new derived sessions ifauthorized.
