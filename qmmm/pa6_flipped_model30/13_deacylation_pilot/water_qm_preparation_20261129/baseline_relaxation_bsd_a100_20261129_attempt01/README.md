# BSD 101-QM baseline — original-seed restart after PI host redirection

**Running on bsd-a100**, tmux `deacyl_qm101_relax250_bsd_20261129`, native Sander
PID3894408, CPU10, nice15. Actual native output and restart advancement were verified
at approximately 22:43 UTC / 17:43 EST on 29 November. See
[startup_native_audit.json](startup_native_audit.json).

The PI explicitly preferred bsd-a100 because SXO is using Geranium. Only our verified
Geranium native PID4025993 was terminated; absence and exit143 were confirmed.
The interrupted Geranium attempt and all partial outputs remain preserved.
This BSD attempt starts from the **original 90.2 ps native frame**, not an accepted
Geranium checkpoint and not a continuation of optimizer history.

Before the bounded baseline, one native 101-QM zero-cycle probe passed verified
SCC without retries or electronic-temperature changes, finite energy and exact
coordinate/box retention. Its DFTB SCF energy was −11245.92419794121 kcal/mol versus
the Geranium reference −11245.924197941247: agreement within 4e-11 kcal/mol.
See [probe_acceptance.json](probe_acceptance.json). A full force-vector finiteness
claim remains unverified; there is no new force-export infrastructure.

The existing qualified DGX runtime is under
`/home/jpc/code/ambertools26_joint_20261129/venv`. Exact engine/parameter and existing
LAPACK/BLAS-sidecar hashes passed. The eight existing relay workers use CPUs2–9;
the added physical core10 and its sibling138 were quiet and do not overlap those
workers' physical cores. One thread, no GPU, nice15, and the existing 15 GiB disk
reserve are explicit. No existing job, source snapshot or runtime was changed.

Baseline limits remain **250 optimizer cycles / 900 seconds**, with the same
unrestrained LBFGS input and original 12 Å movable region. It retains all 104,922
atoms, 101 real QM atoms, formal charge−2, eight link atoms, the retained amine,
neutral Nalpha NH2, transferred HG1 on the amine and the whole neutral water.
It is a **nonreactive seed-relaxation diagnostic**; initial water geometry is still
3.944 Å / 80.1°. No water driving, proton/angle/force restraint, acid/base mechanism,
reaction path, MD or US is introduced.

Exact remote directory:
`/home/jpc/projects/covalent-enzyme-design-joint-20261129/qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/baseline_relaxation_bsd_a100_20261129_attempt01`.

`run.sh` checks pins, disk and resources; it permits the baseline only after the
expanded-QM probe passes parity. On native termination, the retained `postcheck.py`
writes `acceptance.json` with separate process, SCC, native force evidence and
chemical/proton/water/boundary checks. No continuation follows automatically.
Inspect `exit_code.txt`, `ended_utc.txt`, `postcheck.log` and `acceptance.json` at
that remote directory after completion. Do not infer convergence from startup.

The automatic timeout bounds this one attempt. If an earlier stop is requested,
first reverify the native PID's executable, full command, working directory,
parent/start identity and affinity; signal only that verified process and preserve
the partial attempt. Never signal all Sander jobs or a shared tmux server.

Small scripts, inputs, manifests, JSON receipts and this note are review artifacts.
Topology, restart, trajectory, path and force arrays remain scientific artifacts;
they need not be staged for this handoff.
