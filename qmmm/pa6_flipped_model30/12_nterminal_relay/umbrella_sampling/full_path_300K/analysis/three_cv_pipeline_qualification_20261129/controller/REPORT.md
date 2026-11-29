# Compact multi-host native return and checkpoint controller

Qualified source is in `source/`. No collector or MD was launched by this preparation. Six focused tests passed; combined new transport/monitor coverage is 87% (90%/84%); Ruff passed. `collection.py` and `checkpoint.py` are byte-identical copies of the qualified future sidecar modules. Existing frozen 146-history controller files were untouched.

The deployment may assign arbitrary disjoint sets of labels from a canonical cohort to hosts. A remote configuration can contain all 28 histories while executing only its assigned subset. Every cohort's assignment union must equal its complete label inventory. The canonical joint preparation remains the one 28-history local cohort; it is never replaced with a retargeted remote configuration. The new registry can combine the existing 24 histories and all 28 joint histories, against the explicit latest-122 baseline of 139,200 accepted frames (174 histories in total).

Each deployment supplies local/remote prepared paths, the local pinned snapshot of the qualified remote JSON and its hash, exact labels, explicit strict known-host SSH arguments, and pinned runtime qualification receipts with required JSON predicates. The transport compares physical Hamiltonian, temperature, method/system/proton inventory, reference path, all stage biases/metadata and frozen payload hashes with the canonical configuration. It verifies actual local frozen input bytes and the current remote configuration hash. Remote path/source identities remain explicit in the deployment manifest and remote snapshot.

Return is scoped to assigned label folders and compact JSON/CSV/DAT files. `prepared.json` and `prepared.sha256` are explicitly excluded; rsync does not delete. Accepted receipts, sourceproof files, observables and process records preserve their exact bytes and relative directory layout. Original MDIN/RST/seed inputs stay local and pinned. Native accepted-stage parsing and parity checks use the qualified collection implementation. Geometry summaries are available before common production horizons; no chemical-state censoring occurs.

The loop polls every 300 seconds for at most 72 hours, validates immutable pins and native outcomes, and dispatches the qualified `run_registry_checkpoint` when every registered history reaches the same 10/15 ps production prefix. The first 5 ps production discard is applied once by the qualified collector. The registry binds both baseline source and weights hashes, and the controller validates explicit baseline history/frame counts. Disconnected fits, native failures, changed hashes, changed configuration or incomplete assignments stop explicitly with journal and status records; no native process is launched or signaled.

Configuration fields:

- `registry`, `frozen`, `output`: absolute canonical registry, baseline directory and new output directory.
- `baseline_scope`: explicit `histories` and `frames` (122 and139200 for this campaign).
- `poll_seconds`:300; `deadline_hours`:positive and≤72.
- `pinned_sha256`: absolute registry, both baseline files, all frozen imported sources and other immutable inputs mapped to SHA256. Config itself is pinned at startup.
- `deployments`: entries containing `host`, `ssh_args`, `local_prepared`, `remote_prepared`, `remote_snapshot`, `remote_sha256`, `labels`, `gates`.
- `gates`: entries with `path`, `sha256`, and nonempty `required_fields` mapping dotted JSON field names to required values.
- `journal`: `script`, `log`, `agent`.

Run the new controller only after root freezes sources, supplies the accepted deployment manifest and verifies all runtime gates:

```bash
PYTHONPATH=<frozen-full-src>:<controller-source> uv run python <controller-source>/joint_return_monitor.py <config.json>
```

Root owns the tmux launch, schedule and any host commands. The expected runtime worker count remains 28 for each full joint native configuration, independent of per-host assigned labels. No concurrency limit is imposed by this collector.
