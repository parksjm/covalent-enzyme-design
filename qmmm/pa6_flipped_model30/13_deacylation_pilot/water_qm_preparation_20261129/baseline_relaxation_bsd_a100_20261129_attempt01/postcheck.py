"""Record process, native force and chemistry separately for one bounded attempt."""

from __future__ import annotations
import json
import re
from pathlib import Path
import numpy as np
from parmed.amber import AmberParm, Rst7
from parmed.amber.mask import AmberMask
from dftb_scc_validation import audit_dftb_scc


def main() -> None:
    """Audit retained native outputs without launching a continuation."""
    b = Path(".")
    text = (
        (b / "minimize.mdout").read_text(errors="replace")
        if (b / "minimize.mdout").exists()
        else ""
    )
    scc = audit_dftb_scc(text)
    code = int((b / "exit_code.txt").read_text())
    d = json.loads((b / "preparation.json").read_text())
    evidence = [
        line
        for line in text.splitlines()
        if re.search(
            "gradient|GMAX|converged|Maximum number|maximum.*cycles|MAXCYCLE",
            line,
            re.I,
        )
    ]
    r = {
        "schema_version": 1,
        "process": {
            "exit_code": code,
            "started_utc": (b / "started_utc.txt").read_text().strip(),
            "ended_utc": (b / "ended_utc.txt").read_text().strip(),
            "timeout_seconds": 900,
            "cycle_budget": 250,
            "CPU": 10,
            "nice": 15,
        },
        "SCC": scc,
        "force": {
            "explicit_convergence_marker": bool(
                re.search(r"Optimization\s+converged", text, re.I)
            ),
            "native_evidence_last80lines": evidence[-80:],
            "full_force_vector_directly_verified": False,
        },
        "chemistry": {"evaluated": False},
        "automatic_followon": False,
    }
    if (b / "minimize.ncrst").exists():
        top = AmberParm("system.prmtop")
        initial = Rst7.open("model_frozen_source.ncrst")
        final = Rst7.open("minimize.ncrst")
        x = np.asarray(final.coordinates).reshape(-1, 3)
        y = np.asarray(initial.coordinates).reshape(-1, 3)
        active = np.array(AmberMask(top, d["active_mask"]).Selection(), dtype=bool)
        pairs = {
            "acyl_C_OG1": (19916, 13916),
            "C_Nleaving": (19916, 19929),
            "Nalpha_H1": (13905, 13906),
            "Nalpha_H2": (13905, 13907),
            "Nleave_HG1": (19929, 13917),
            "Nleave_HN": (19929, 19937),
            "water_O_H1": (85435, 85436),
            "water_O_H2": (85435, 85437),
            "water_O_C": (85435, 19916),
        }
        distances = {
            k: float(np.linalg.norm(x[a - 1] - x[z - 1])) for k, (a, z) in pairs.items()
        }
        v = x[85434] - x[19915]
        w = x[19916] - x[19915]
        angle = float(
            np.degrees(
                np.arccos(
                    np.clip(np.dot(v, w) / np.linalg.norm(v) / np.linalg.norm(w), -1, 1)
                )
            )
        )
        proton = all(
            0.8 < distances[k] < 1.3
            for k in ["Nalpha_H1", "Nalpha_H2", "Nleave_HG1", "Nleave_HN"]
        )
        r["chemistry"] = {
            "evaluated": True,
            "all_atoms": len(x),
            "finite_coordinates": bool(np.isfinite(x).all()),
            "distances_A": distances,
            "water_C_O_angle_deg": angle,
            "near_attack_geometry": bool(
                distances["water_O_C"] <= 3.5 and 95 <= angle <= 125
            ),
            "original_protons_retained": proton,
            "acyl_retained": bool(
                1.1 < distances["acyl_C_OG1"] < 1.8 and distances["C_Nleaving"] > 2
            ),
            "water_intact": bool(
                all(0.7 < distances[k] < 1.4 for k in ["water_O_H1", "water_O_H2"])
            ),
            "frozen_max_displacement_A": float(np.max(np.abs(x[~active] - y[~active]))),
            "box_unchanged": bool(np.array_equal(initial.box, final.box)),
        }
    r["status"] = (
        "completed_review_required"
        if code == 0 and scc["verified_scc_history"]
        else "failed_or_timeout_preserved_review_required"
    )
    (b / "acceptance.json").write_text(json.dumps(r, indent=2) + "\n")


if __name__ == "__main__":
    main()
