# Actual pooled80 warm-start acceleration

The first fixed 5 ps bootstrap draw of the frozen 100-state, 97,100-frame pool
required 83.088 s from zero and 13.776 s from the accepted full-point offsets
(6.03x). Gauged offsets/full logweights agreed within 1.7e-13; all five
projected PMFs agreed within 6.2e-14 kcal/mol, with identical finite masks
and overlap components. This is numerical initialization only. Every draw
resamples and globally refits the original cross-bias equations. Seeds,
lineage counts, solver/tolerance, grids, reference bins, 200 replicates and
5/2.5 ps blocks are unchanged.

11 focused regressions passed. New executable core and upstream-handshake
coverage are both 100%. No dependencies were added.

## Runtime

Immutable runtime: `/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/support_refresh_20261128_evening/pooled80_uncertainty/warmstart_overlay_001`

Tmux: `relay_pooled80_warm_ci_20261128` and
`relay_latest106_warm_ci_queue_20261128`. Each uses nice 15, CPU affinity 0,1
and numerical-library thread counts of one. The original derived CI and waiting
queue were verified by exact session/PGID/command membership before TERM.
The supersession receipt retains identities and original status digests.
Original logs, partials, job history and pinned queue source remain preserved.
MD and the independent point monitor were unchanged.

The new queue reads `upstream_config.json`: it requires the exact replacement
runner, exit status zero, both prescribed groups in the completed progress
receipt, and 200 rows in every projected bootstrap output before release.
It continues to validate the original pinned latest106 source manifest.

## Reproduce focused checks

`uv run pytest provenance/relay_pooled80_warmstart_20261128/test_warmstart.py`

This compact package contains the changed estimator snapshot, review patch,
runner, replacement queue, tests and manifests; full frozen dependencies and
scientific arrays remain under the immutable runtime. Process completion
does not establish ergodicity or sampling convergence; original conditional
pointwise interval acceptance qualifications remain in force.
