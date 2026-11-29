# Bounded nonreactive 101-QM baseline relaxation — attempt 01

**INTERRUPTED at 22:40:16 UTC / 17:40:16 EST by the PI's explicit redirection to
bsd-a100 because SXO is using Geranium.** Only the verified native PID4025993
received TERM; its absence was verified and exit 143 recorded. Preserve the partial
outputs and [interruption receipt](interruption_PI_host_redirect.json). Do not
resume this attempt. The new bsd-a100 attempt starts from the original seed and
does not resume this optimizer's history. The startup account below is retained
as history.

**Started on Geranium at approximately 22:39 UTC / 17:39 EST, 29 November.**
Tmux: `deacyl_qm101_relax250_20261129`. Actual native startup was verified:
Sander PID4025993, CPU1, nice15, RN state, 99.8% CPU; timeout parent PID4025992.
Native output, restart and existing DL-FIND path files were advancing. No waiting
for completion or automatic continuation is implied by this startup record.

Remote directory equals this directory's absolute Violet path:
`/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/baseline_relaxation_geranium_20261129_attempt01`.

This is one **nonreactive seed-relaxation diagnostic**, with at most **250 optimizer
cycles and 900 seconds**. It starts from the original 90.2 ps float32-derived frame,
not the probe restart. The existing closest water remains explicitly unqualified
as an attacker. No acid/base mechanism, water driving, reaction coordinate,
positional restraint, proton restraint or new protonation state is imposed.

The existing proposed LBFGS/CART input was changed only in `maxcyc=40000→250`,
`maxcycle=40000→250`, and `ntpr=25→10`. The reversible
[authorized_input.diff](authorized_input.diff) records those changes. All method,
electronic, cap, step, tolerance, fixed-exterior and QM/MM settings are preserved:
101 real QM atoms, charge −2, eight links, 378 electrons including caps, the same
4,165 movable atoms/12 Å region, retained amine and original proton inventory.
The copied input's historical UNLAUNCHED title is superseded by this startup record.

`run.sh` checks the original inputs/runtime/parameter hashes, confirms CPU1 and
sibling25 have no competing user process above 10% CPU, checks library resolution,
then runs one nice15/taskset CPU1 native process with a 900 s timeout. GPU visibility
is empty. No worker or source snapshot from the ongoing campaigns was changed.

On native termination, `postcheck.py` writes `acceptance.json`, separating:

- Process exit/timeout and SCC history;
- Native force/convergence evidence, without claiming a direct full-vector audit;
- Acyl C–OG1/C–leaving-N geometry, Nalpha H1/H2, retained amine HG1/HN, intact
  entering water, Owater–C distance/attack angle, frozen atoms and periodic box.

No follow-on is launched. Failed/timeout outputs remain evidence and need review;
no SCC retuning or method substitution is implemented. A finite process exit or
optimizer result alone does not establish retained chemistry or force convergence.

For later inspection, read `exit_code.txt`, `ended_utc.txt`, `postcheck.log` and
`acceptance.json` in that remote directory. The automatic timeout handles the
bounded attempt. Any earlier requested stop must first reverify the native PID's
command, `/proc/PID/cwd`, parent, start identity and CPU affinity, then send TERM
only to that verified process. Do not signal a name, all Sander processes, tmux
server, or unrelated group. Preserve the attempt and any partial restart/logs.

The earlier native zero-cycle receipt is in the sibling
`native_probe_geranium_20261129_attempt01/`: SCC, energy and finite native RMS/GMAX
passed with identical coordinates; component-wise full-force verification remains
unmeasured. This baseline was separately authorized and does not rewrite that gate.

Small launch/proof files are suitable for review. Keep topology, restart, trajectory,
path and force arrays as local scientific artifacts rather than staging them here.
