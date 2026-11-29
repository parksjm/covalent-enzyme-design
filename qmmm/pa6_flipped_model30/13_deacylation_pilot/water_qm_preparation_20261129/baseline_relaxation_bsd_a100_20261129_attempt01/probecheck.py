"""Gate the bounded baseline on native 101-QM SCC/energy/coordinate parity."""

from __future__ import annotations
import json
import re
from pathlib import Path
import numpy as np
from parmed.amber import Rst7
from dftb_scc_validation import audit_dftb_scc


def main() -> None:
    """Check only the completed native probe; launch nothing."""
    p = Path(".")
    text = (p / "probe.mdout").read_text(errors="replace")
    scc = audit_dftb_scc(text)
    energies = re.findall(r"QMMM: SCF Energy\s*=\s*([-0-9.]+) KCal/mol", text)
    energy = float(energies[-1]) if energies else None
    initial = Rst7.open("model_frozen_source.ncrst")
    final = Rst7.open("probe.ncrst")
    a = np.asarray(initial.coordinates).reshape(-1, 3)
    b = np.asarray(final.coordinates).reshape(-1, 3)
    r = {
        "schema_version": 1,
        "host": "bsd-a100",
        "SCC": scc,
        "DFTB_SCF_kcal_mol": energy,
        "reference_Geranium_DFTB_SCF_kcal_mol": -11245.924197941247,
        "same_coordinates": bool(np.array_equal(a, b)),
        "same_box": bool(np.array_equal(initial.box, final.box)),
        "finite_coordinates": bool(np.isfinite(b).all()),
        "full_force_vector_verified": False,
    }
    r["passed"] = bool(
        scc["verified_scc_history"]
        and energy is not None
        and abs(energy - r["reference_Geranium_DFTB_SCF_kcal_mol"]) < 1e-6
        and r["same_coordinates"]
        and r["same_box"]
        and r["finite_coordinates"]
    )
    (p / "probe_acceptance.json").write_text(json.dumps(r, indent=2) + "\n")
    if not r["passed"]:
        raise ValueError("Native101QMprobeparityfailed; baselineblocked")


if __name__ == "__main__":
    main()
