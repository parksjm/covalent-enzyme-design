"""Freeze a bounded actual-peak DIRECT numerical-stabilization experiment."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import re
import shutil
from datetime import datetime, timedelta, timezone

import numpy as np
from parmed.amber import Rst7
from nyl12_covalent.relay_umbrella_cv import FEATURES, RelayBiasWindow

BASE = Path(__file__).resolve().parent
PARENT = BASE.parent / "attempt06_k50"
TARGET = [-0.13, 0.40, -0.67]


def digest(path: Path) -> str:
    """Return the SHA256 of one retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ramp_schedule(start: list[float]) -> list[list[float]]:
    """Advance each center by no more than .2 Angstrom per one ps stage."""
    count = max(1, math.ceil(max(abs(a - b) for a, b in zip(start, TARGET)) / 0.2))
    return [
        np.asarray(start).tolist(),
        *[
            (np.asarray(start) + (np.asarray(TARGET) - start) * i / count).tolist()
            for i in range(1, count + 1)
        ],
    ]


def main() -> None:
    """Prepare new inputs without modifying any native source or failed attempt."""
    old = json.loads((PARENT / "prepared.json").read_text())
    for name in [
        "system.prmtop",
        "parameters.json",
        "native_build_acceptance.json",
        "record_agent_action.py",
        "source.mdin",
    ]:
        shutil.copy2(PARENT / name, BASE / name)
    shutil.copytree(
        PARENT / "source", BASE / "source", ignore=shutil.ignore_patterns("__pycache__")
    )
    for owner in ["OG", "Nalpha"]:
        shutil.copy2(PARENT / f"seed_{owner}.ncrst", BASE / f"seed_{owner}.ncrst")
    native = Path(
        "/data/jpc/covalent-enzyme-design/analysis/direct_opposite_start_20261201/attempt03"
    )
    parent = json.loads((PARENT / "parent_prepared.json").read_text())
    leave = next(w for w in parent["windows"] if w["label"] == "pair26_Nleave")
    candidates = [
        Path(leave[k])
        for k in ["seed", "source", "seed_restart", "initial_restart"]
        if k in leave
    ]
    if not candidates:
        candidates = [native / "pair26_Nleave" / "00_canary" / "input.ncrst"]
    seed_leave = next(p for p in candidates if p.is_file())
    shutil.copy2(seed_leave, BASE / "seed_Nleave.ncrst")
    roles = old["roles_1based"]
    active = np.array(old["active_ids_0based"])
    ref = np.asarray(Rst7.open(str(PARENT / "seed_OG.ncrst")).coordinates).reshape(
        -1, 3
    )
    frozen = np.ones(len(ref), bool)
    frozen[active] = False
    source = (BASE / "source.mdin").read_text()
    rows = []
    lineage = {}
    for index, owner in enumerate(["OG", "Nleave", "Nalpha"]):
        seed = BASE / f"seed_{owner}.ncrst"
        rst = Rst7.open(str(seed))
        xyz = np.asarray(rst.coordinates).reshape(-1, 3)
        if not np.array_equal(xyz[frozen], ref[frozen]):
            raise ValueError(
                "Native seed frozen exterior differs from qualified DIRECT"
            )

        def dist(a: str, b: str) -> float:
            return float(np.linalg.norm(xyz[roles[a] - 1] - xyz[roles[b] - 1]))

        q = [
            dist("carbon", "leaving_n") - dist("carbon", "og1"),
            dist("og1", "hg1") - dist("leaving_n", "hg1"),
            dist("og1", "hg1") - dist("nalpha", "hg1"),
        ]
        lineage[owner] = {
            "seed": str(seed),
            "sha256": digest(seed),
            "q_acyl_q_h_q_act_A": q,
            "full_native_source": str(
                seed_leave if owner == "Nleave" else PARENT / f"seed_{owner}.ncrst"
            ),
            "frozen_exact": True,
        }
        inventory = {}
        for hydrogen in [1639, 2733, 2734, 13906, 13907, 13917, 13921, 13931, 19937]:
            ranked = sorted(
                (float(np.linalg.norm(xyz[hydrogen - 1] - xyz[o - 1])), o)
                for o in [
                    1637,
                    1638,
                    2731,
                    2732,
                    13905,
                    13916,
                    13919,
                    13920,
                    13930,
                    14559,
                    14560,
                    14578,
                    14579,
                    19917,
                    19929,
                ]
            )
            a, b = ranked[:2]
            shared = b[0] - a[0] < 0.2 or (a[0] >= 1.1 and b[0] <= 1.3)
            inventory[str(hydrogen)] = {
                "nearest_two": ranked[:2],
                "state": "shared" if shared else str(a[1]),
            }
        lineage[owner]["actual_initial_all9H"] = inventory
        centers = ramp_schedule(q)
        specs = [("00_start_canary", 100, centers[0], 10)]
        for i, c in enumerate(centers[1:]):
            specs.append(
                (
                    f"{i + 1:02d}_ramp_1ps_excluded",
                    4000,
                    c,
                    10 if i < len(centers) - 2 else 25,
                )
            )
        specs += [
            ("50_target_canary", 1000, TARGET, 25),
            ("60_equilibration_5ps_excluded", 20000, TARGET, 25),
        ]
        specs += [
            (f"{70 + i:02d}_production_{5 * (i + 1)}ps", 20000, TARGET, 25)
            for i in range(3)
        ]
        stages = []
        folder = BASE / owner
        folder.mkdir()
        for n, (label, steps, center, k) in enumerate(specs):
            stage = folder / label
            stage.mkdir()
            bias = {
                "feature_names": ["q_acyl", "q_h", "q_act"],
                "centers_A": center,
                "force_constants": [100, 100, k],
                "outer_extent_A": 10.0,
            }
            RelayBiasWindow(**bias)
            text = re.sub(r"\bnstlim\s*=\s*\d+", f"nstlim={steps}", source)
            text = re.sub(r"\bdt\s*=\s*[\d.]+", "dt=0.0002500", text)
            text = re.sub(r"\big\s*=\s*\d+", f"ig={203203700 + index * 100 + n}", text)
            text = re.sub(r"\bnmropt\s*=\s*\d+", "nmropt=1", text)
            text = re.sub(
                r"\bntpr\s*=\s*\d+",
                "ntpr=10" if "canary" in label else "ntpr=200",
                text,
            )
            text = re.sub(
                r"\bntwx\s*=\s*\d+",
                "ntwx=10" if "canary" in label else "ntwx=200",
                text,
            )
            text = re.sub(
                r"(type='DUMPFREQ',\s*istep1=)\d+",
                r"\g<1>" + ("10" if "canary" in label else "200"),
                text,
            )
            if n == 0:
                text = text.replace("irest=1, ntx=5", "irest=0, ntx=1").replace(
                    "temp0=300.0", "temp0=300.0, tempi=300.0"
                )
            if "DISANG=" not in text:
                text += "\nDISANG=umbrella.RST\nDUMPAVE=umbrella_coordinate.dat\n"
            (stage / "run.mdin").write_text(text)
            (stage / "umbrella.RST").write_text(
                "".join(
                    FEATURES[f].amber_restraint(c, force)
                    for f, c, force in zip(
                        bias["feature_names"], center, bias["force_constants"]
                    )
                )
            )
            stages.append({"label": label, "steps": steps, "bias": bias})
        rows.append(
            {
                "label": owner,
                "seed": str(seed),
                "bias": stages[-1]["bias"],
                "stages": stages,
            }
        )
    old.update(
        topology=str(BASE / "system.prmtop"),
        windows=rows,
        all_biases=old["all_biases"][:63] + [r["bias"] for r in rows],
        deadline_utc=(datetime.now(timezone.utc) + timedelta(hours=36)).isoformat(),
        elapsed_limit_hours=36,
        source_seeds=lineage,
    )
    old["adopt_initial_native_from"] = str(BASE.parent / "attempt09_actualpeak")
    old["physics"] = (
        "Original DIRECT Hamiltonian, charge, frozen exterior and SCF; focused actualpeak target experiment with dt.25fs, incrementalcenter/forcepreparation; olddt.5fs"
    )
    (BASE / "prepared.json").write_text(json.dumps(old, indent=2) + "\n")
    (BASE / "seed_lineage.json").write_text(json.dumps(lineage, indent=2) + "\n")
    manifest = {
        str(p.relative_to(BASE)): digest(p)
        for p in BASE.rglob("*")
        if p.is_file()
        and "__pycache__" not in str(p)
        and p.name not in ["manifest.json", "prepared_acceptance.json"]
    }
    (BASE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (BASE / "prepared_acceptance.json").write_text(
        json.dumps(
            {
                "prepared": True,
                "target": TARGET,
                "seeds": lineage,
                "all_stages_dt_ps": 0.00025,
                "max_center_rate_A_ps": 0.2,
                "production_gate": "all3targetcanariesSCC,chemical,frozen,actualbiaspassed",
                "pooling_authorized": False,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
