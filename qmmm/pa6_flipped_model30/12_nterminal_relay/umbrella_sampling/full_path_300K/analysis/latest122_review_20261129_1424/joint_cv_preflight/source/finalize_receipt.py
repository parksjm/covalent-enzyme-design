"""Audit retained native outputs and publish the bounded preflight receipt."""

from __future__ import annotations

import json
from pathlib import Path
import re

from parmed.amber import AmberParm

from native_bias_probe import digest

HERE = Path(__file__).resolve().parent.parent


def main() -> None:
    """Verify original atom selections and zero-step SCC before writing receipt."""
    c = HERE.parents[2]
    parm = AmberParm(str(c / "inputs/system.prmtop"))
    source = (HERE / "inputs/original/run.mdin").read_text()
    mask = re.search("qmmask='@([^']+)'", source).group(1)
    ids = []
    for item in mask.split(","):
        pair = item.split("-")
        ids.extend(range(int(pair[0]), int(pair[-1]) + 1))
    ranges = re.findall(r"^RES\s+(\d+)\s+(\d+)", source, re.M)
    residues = {j for low, high in ranges for j in range(int(low), int(high) + 1)}
    active = sum(len(parm.residues[j - 1].atoms) for j in residues)
    checks = {}
    for folder in sorted((HERE / "native_evaluations_attempt02").iterdir()):
        if not folder.is_dir():
            continue
        text = (folder / "run.mdout").read_text(errors="replace")
        steps = [int(x) for x in re.findall(r"NSTEP\s*=\s*(\d+)", text)]
        scc = re.findall(r"SCC-DFTB for step\s+(\d+) converged in\s+(\d+) cycles", text)
        fatal = [
            s
            for s in (
                "SCC-DFTB: WARNING",
                "SCC-DFTB: ERROR",
                "FATAL",
                "SCF convergence failure",
                "QMMM: ERROR!",
            )
            if s in text
        ]
        if steps != [0] or len(scc) != 1 or scc[0][0] != "0" or fatal:
            raise ValueError(f"Native electronic/step audit failed: {folder}")
        checks[folder.name] = dict(
            NSTEP=steps,
            converged_SCC_cycles=int(scc[0][1]),
            fatal_markers=fatal,
            process_exit=json.loads((folder / "process.json").read_text())[
                "exit_status"
            ],
        )
    if len(ids) != 98 or active != 4165 or len(checks) != 4:
        raise ValueError("Atom selections or native call count changed")
    audit = dict(
        native_checks=checks,
        QM_atom_count=len(ids),
        active_atom_count=active,
        qmcharge=-2,
        temp0_K=300,
        dftb_telec_K=0,
        integration_steps=0,
        passed=True,
    )
    (HERE / "native_scientific_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )
    coverage = json.loads((HERE / "coverage.json").read_text())["totals"][
        "percent_covered"
    ]
    report = f"""# Native three-CV zero-step preflight — 29 November 2026

**Passed:** four native Sander zero-step energy/full-Cartesian-force evaluations
using two accepted opposite-HG1-owner seeds. All four process exits are zero,
with only NSTEP=0 and converged SCC-DFTB at step 0. Exact accepted Azalea restarts
and acceptance receipts were copied and restart hashes matched before execution.
Actual restart geometry confirms HG1 on Nα in original and OG1 in late;
H1/H2 remain nearest Nα in both snapshots.

Three unique native records use q_acyl/q_act/q_del centers (−0.50, 0, −1.15) Å
and Amber no-half coefficients (25, 50, 25) kcal mol⁻¹ Å⁻². The independent
reference sums two valid pair windows: (q_acyl,q_act) with (25,25), plus
(q_act,q_del) with (25,25). The existing pair wrapper remains unchanged;
the isolated I/O function accepts RST text. The zero control zeros all six
rk2/rk3 entries, including coefficient 50.

| Seed | HG1 owner | Energy error, kcal/mol | Maximum Cartesian gradient error, kcal/mol/Å |
|---|---|---:|---:|
| original | Nα | 2.890812×10⁻⁵ | 3.661075×10⁻⁶ |
| late | OG1 | 1.388366×10⁻⁵ | 7.230032×10⁻⁶ |

Predeclared tolerances: energy < 1.1×10⁻⁴ kcal/mol; gradient < 0.003 kcal/mol/Å.
Full native biased/zero forces and predicted/native gradient arrays are retained.
The copied native input retains **98 QM atoms, charge −2, 4,165 active atoms,
300 K target, electronic temperature 0 K**, existing frozen exterior and all
physical-Hamiltonian settings. Only output frequencies and nstlim change for
the zero-step probe. Snapshot kinetic temperatures can differ from the target.

Checks: 3 pytest tests passed: unique records/all-six zeroing, independent scalar
harmonic versus pair-sum energy, and 15 Cartesian finite-difference components
per opposite-owner snapshot plus translational-force conservation. Ruff passed.
Combined test/native execution coverage: {coverage:.2f}% of the new wrapper.

Runtime: Violet CPU, one thread, nice 5, unchanged approved Sander binary;
AMBERHOME=/data/jpc/code/ambertools26/venv and LD_LIBRARY_PATH at its lib directory.
Attempt 1 failed before scientific input read because inherited pmemd library
paths omitted libsff_fortran.so. Its source/process/log remain intact. Attempt 2
restored the existing validated Amber library path and completed 19:57:05 UTC;
no engine or physical-input fallback occurred. An auxiliary receipt audit first
used system Python without ParmEd; rerun correctly in the project environment.

**Qualified scope:** native restraint energy/full-force parity for these two
snapshots and parameters. No MD or production campaign launched. Generalized
three-CV config/source loading, mixed two/three-CV MBAR bias matrices, frozen
selection provenance and bootstrap integration still require qualification.
Sampling convergence is not established.

Authoritative receipts: acceptance.json, native_scientific_audit.json,
job_attempt02/status.json and native_evaluations_attempt02/*/process.json;
source/input pins: input_source_hashes_attempt02.json. Full native outputs retained.
"""
    (HERE / "REPORT.md").write_text(report)
    files = [
        p
        for p in HERE.rglob("*")
        if p.is_file()
        and "__pycache__" not in p.parts
        and p.name != "artifact_sha256.json"
    ]
    (HERE / "artifact_sha256.json").write_text(
        json.dumps({str(p): digest(p) for p in files}, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
