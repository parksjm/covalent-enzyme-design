# Neutral-QM-water model preparation — 29 November 2026

**Engineering preparation passed; native SCC/energy/full-force qualification is
pending. No native probe, optimization, MD, reaction path or US was launched.**

The real starting point is original `hydration_reconnaissance/extend_17/trajectory.nc`,
native frame **84 (1-based), 90.199996948 ps**. Existing WAT23286 is promoted intact:
O85435, H85436 and H85437. Its O–acyl-C distance **3.94358 Å** and
O–C–Ocarbonyl angle **80.081°** fail the established ≤3.5 Å / 95–125° gate.
This is explicitly a **nonreactive preorganization starting point**, not a qualified
attacking water, deacylation intermediate or mechanistic result.

## Prepared model and invariants

See [preparation.json](model01_native90p2ps/preparation.json) and
[qualification.json](model01_native90p2ps/qualification.json).

- Original topology copied byte-for-byte: all **104,922 atoms**, **66,496 H**,
  atom IDs, ions, retained amine product and partial charges unchanged.
- Real QM atoms **98→101**; formal QM charge **−2**, singlet, **eight identical
  covalent boundary cuts**; electron count including link H **368→378**.
- Original **4,165 movable atoms / 12 Å region** unchanged. The entire entering
  water was already movable. No classical covalent parameters were added.
- Nalpha remains NH2: H1/H2 distances 1.017/1.031 Å. The retained leaving amine
  keeps transferred HG1 and HN: 1.027/1.002 Å. No proton was added, removed or moved.
- The original topology's total partial charge is **−0.00400495 e**; that existing
  residual is preserved, not silently neutralized. It is distinct from the formal
  QM charge. The neutral water adds zero topology charge.

`model_frozen_source.ncrst` is an exact roundtrip of the selected native trajectory
coordinates promoted from float32 to float64. It defines a **new frozen baseline**.
It is not claimed identical at 1e-6 Å to the earlier high-precision endpoint.
Future force/exterior checks for this model must use this baseline. The 101-QM
Hamiltonian must not be spliced into 98-QM absolute energies or PMFs.

## Inputs, execution and pending gate

[probe.mdin](model01_native90p2ps/probe.mdin) requests a zero-cycle native
energy/gradient evaluation with the inherited DFTB3, electronic 0 K, SCC settings,
QM/MM electrostatics, cap settings and flexible QM hydrogens. It uses the exact
movable group cards. The native executable and all 16 existing CHNO 3ob parameter
files are hash-pinned in the preparation/qualification records.

[proposed_minimize.mdin](model01_native90p2ps/proposed_minimize.mdin) retains the
accepted source LBFGS/CART, force/energy tolerances and step settings, with finite
`maxcyc=maxcycle=40000` budgets. It has no positional or reaction restraints; the
original outer region remains frozen. This input is proposed and **unlaunched**.

The explicit future working directory is `model01_native90p2ps`; native filename
arguments are relative basenames shorter than 256 bytes. The proposed probe argv
is recorded in `preparation.json`. Before native use, qualify an actually spare
approved CPU and the pinned executable/runtime, then require explicit native SCC,
finite energy and full analytic-force evidence. The zero-cycle input has not been
native-validated here; any full-force export mechanism must itself be checked.
There is no automatic launch or follow-on.

## Reuse and verification

Reusable entry point: `scripts/prepare_deacylation_qm_water.py`, backed by
`src/nyl12_covalent/deacylation_qm_water.py`. It accepts another exact saved frame
and existing intact neutral water in the same audited 98-QM campaign. It rejects
partial-QM/inactive/charged/nonwater inputs, altered link cuts, unexpected source
protocols, bad frame indices and output-directory reuse. It copies the existing
topology and all coordinates rather than rebuilding or inserting atoms.

Actual preparation ran in tmux `deacyl_qm_water_prepare_20261129` using `uv`,
explicit one-thread settings and the existing environment. Source snapshots,
hashes and logs are in `source_snapshot/` and `job/`.

Checks: **18 focused pytest tests passed; Ruff lint/format passed**. Coverage is
**92% combined focused tests plus the real model-preparation integration run**
(unit tests alone: 56%). Existing source native workers and their snapshots were
not changed. No full-suite run or new dependency was needed.
