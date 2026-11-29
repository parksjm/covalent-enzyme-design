# Geranium 101-QM zero-cycle preflight — attempt 01

**Native SCC, finite energy, finite RMS/GMAX and exact coordinate retention passed.
The direct full-force-vector gate remains HELD: this input did not export that
array.** See [native_acceptance.json](native_acceptance.json).

One native invocation ran on Geranium CPU 1, nice 15, with a 300 s timeout,
in tmux `deacyl_qm101_probe_20261129`. It exited 0 after 3.43 s, at 22:35:38 UTC
on 29 November. The exact historical environment, executable, shared runtime
libraries, all CHNO DFTB parameters and input hashes passed before execution.
The machine load was approximately 2 on 24 physical cores; the two other-user
GPU jobs used CPU cores 9/13, and core 1 plus sibling 25 were quiet.

Native output confirms 101 real QM atoms, charge −2, singlet, eight link atoms,
`qmshake=0`, `maxcyc=0`, no restraints and the unchanged movable group.
SCC converged in 26 cycles, then two cycles on final reevaluation; the existing
SCC audit verified the history without recovery or temperature changes.
DFTB SCF energy is −11245.924197941247 kcal/mol. Native RMS/GMAX are
21.440/112.80 kcal mol⁻¹ Å⁻¹ (GMAX: CA14640). This is not force convergence.

All 104,922 final atom coordinates and the periodic box equal the new frozen
source exactly. Thus the covalent/proton inventory and nonreactive 3.944 Å/80.1°
water pose are retained. Native minimization bookkeeping labels the final record
`NSTEP1`; there were zero coordinate updates and no MD steps.

No full analytic force array was saved. Finite native RMS/GMAX support a finite
gradient summary, but no component-wise full-vector assertion is made. There was
no second engine invocation, minimization, water driving or reaction calculation.

Immutable inputs, exact run script, runtime/source manifest, resource snapshot,
original native output (including existing NUL bytes), restart and acceptance
receipt are retained locally and at the matching Geranium project path.
The earlier preparation records remain as historical preflight-pending evidence;
this receipt supplies the subsequent native result without rewriting them.
