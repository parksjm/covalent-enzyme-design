# Hydration and physical CPU resource audit

Native snapshot: 2026-11-29T22:30:38.967816+00:00.

| Branch |Inherited ps|Accepted new / target ps|Live new ps (unaccepted)|Stage / PID|Conditional hours to25|New candidate observations|
|---|---:|---:|---:|---|---:|---:|
|replica_02_from_26ps_extend04|26|5.0/25|1.55|extend_06 / [1027528]|30.17|0|
|replica_03_from_41ps_extend07|41|5.0/25|1.55|extend_09 / [1034754]|29.26|0|

Accepted distinct sampling: **111.0ps** (101main +5each). Live partial segments are additional, unaccepted sampling. Both current segments native3100/10000steps; current segment ETA5.5–5.6h. Full allocation conditional ETA approximately30November22:45–23:40EST. Candidate criterion O–C≤3.5Å, angle95–125°; accepted-new candidate counts are zero. MM waters cannot model attack/proton transfer.

|Host|Physical/logical|Load1|Own sander|Quiet physical cores (2s)|
|---|---:|---:|---:|---:|
|violet|24/48|46.0|42|0|
|azalea|28/56|29.2|28|0|
|verbena|16/32|16.0|16|0|
|bsd-a100|128/256|18.7|8|105|
|geranium|24/48|2.0|0|21|

Geranium has 1–4 readily spare physical CPU cores for bounded CPU-only work under PI authorization; use a fresh check and bind one logical CPU per separate physical core, avoiding observed other-user GPU feeder activity. Shared host means zero impact cannot be guaranteed. DGX has much larger technical headroom, but approved eight cores2–9 are occupied; additional allocation beyond2–9 needs explicit scope confirmation. Violet/Azalea/Verbena have no defensible spare physical cores.

Geranium currently has two other-user Python processes (~200% total lifetime CPU) and GPU allocations; do not assume GPU idleness. DGX other-user jobs include five Python3 and two Python processes (~700% aggregate lifetime CPU). No external credentials/data inspected.

- 2s utilization is a snapshot; ps CPU percentages are lifetime averages
- No scheduler command installed when queued object empty; tmux/user processes were inspected
- No jobs started/stopped or affinity changed
- Long branch ETA assumes current measured rate and no candidate/failure gate; previous interrupted wall times are not throughput
- Analysis includes accepted segments only; live partial frames not accepted or analyzed

Evidence: `host_*.json`, `hydration_native.json` (native mdinfo/status/acceptance records and hashes), `probe.py`, `summary.json`; hash manifest accompanies files. No production edits; no tests required for read-only inspection.
