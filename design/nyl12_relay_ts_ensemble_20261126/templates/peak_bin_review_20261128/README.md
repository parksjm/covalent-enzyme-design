# Provisional peak-bin TS-like structure review, 28 November 2026

**Completed update, 28 November:** corrected extraction and independent
exported-restart checks finished with exit0. Current four candidates and the
lead chemical-plausibility review are in `retry_native_hosts/README.md` and
`retry_native_hosts/lead_template_review_20261128.json`. Original attempts below
remain provenance; provisional status concerns TS/sampling/design-input
qualification rather than an unfinished coordinate check.

The mandatory stratum is the registered projected-PMF maximum bin 37:
0.675 <= s < 0.700, center 0.6875. Inputs freeze the 75 ps main + 43
supplemental-history checkpoint (87,700 retained observations); no MBAR refit.
The source projected PMF maximum is 26.366 kcal/mol. Neither that value nor
these snapshots establish converged sampling, a PES saddle, or a committor TS.

`job/command.json`, `job/status.json`, `job/job.log`, and `job/run.sh` are the
persistent execution receipt (tmux `nyl12_peak_bin_review_20261128`). All numerical
thread settings are one; the process runs with nice 15. No simulations or
sequence generation are launched. Original templates and histories are unchanged.

`run_review.py` reconstructs every source row using state order, receipt proofs,
and retained native indices and requires exact equality to all three cached CVs
in q_acyl, q_act, q_del order. The original five reactive heavy atoms and original
6-Angstrom pocket atom set are retained without changing feature weights.
MBAR logweights are normalized separately within each stratum. A global actual
1-medoid is the mandatory peak representative; up to two additional distinct-
window medoids provide validation diversity. The optional 0.40 <= s < 0.55
shoulder is selected separately; its greater mass cannot displace the peak.
Hydrogen identities never censor or drive heavy-feature selection.

Source NC hashes are checked before reading exact native frames. Missing local
NC files are streamed from the authorized Azalea native path, requesting only
pocket atom columns or final selected full frames. No entire NC synchronization
is requested. Local source CSVs and receipts are hash-validated against proofs.
Inputs and relevant original source modules are copied here and hashes recorded.

`selection.json` is written after both strata finish; `acceptance.json` only after
full native frames and exports are available. These outputs are not present merely
because the process was launched. Final exports include heavy and protonated
canonical PDBs, atom maps, exact full protonated restarts, native source lineage,
tracked hydrogen inventory/owners, reactive heavy/proton distances, and severe
nonbonded heavy-contact audit. Review those explicit checks before promotion;
process completion alone does not establish chemistry acceptance. Native 3CV
values are matched from source CSVs; direct full-coordinate 3CV re-evaluation
is a remaining independent check if not separately recorded.

Kish weight ESS (~465.9 for the peak) is not a count of time-independent samples.
Distinct source windows/blocks do not establish independence. Original restraints,
proton inventory, topology and physical Hamiltonian remain provenance inputs;
coordinates are neither optimized nor interpolated.

Verification before launch: Ruff check and compilation passed; two existing
weighted-heavy-selection unit tests passed. New orchestration coverage is not
measured. No production dependencies added.

## Corrected native-host attempt

The first attempt failed after 64 successfully streamed main blocks when a
Geranium cohort-relative trajectory key was incorrectly joined to the main
Azalea root. Its requests, frozen source and process failure are retained.
Successful subsets were buffered in memory rather than persisted per block,
so they cannot be recovered from that failed process. No sample was omitted.

The active corrected attempt is `retry_native_hosts/job`, tmux
`nyl12_peak_native_hosts_20261128`. Every source block carries an explicit host;
cohort-specific native paths come from the accepted preserved `process.json`
working directory. Main sources read Azalea; mixing-six sources read Geranium.
Scientific input snapshots, strata, weights and feature definitions are identical.

Independent verification is queued in `restart_verification_job`, tmux
`nyl12_peak_restart_gate_20261128`. `verify_restarts.py` waits for the corrected
extraction then rereads only the exported selected full restarts, requires their
coordinate/cell identity to exact extracted native frames, verifies selected
CSV source-frame/time and all three CVs, and independently recomputes all five
primitive distances using the validated minimum-image helper. The result is
`retry_native_hosts/selected_restart_verification.json`. Until that file passes,
these are **candidates pending coordinate acceptance**, ineligible for promotion
to accepted LigandMPNN templates. Explicit chemistry/clash review and sampling
limitations remain separate. Five restart-check tests passed; checker coverage
is 100%. Orchestration coverage remains unmeasured. The earlier coordinate-only
watcher watches the failed first attempt and is retained as failed evidence.
