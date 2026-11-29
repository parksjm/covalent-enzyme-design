"""Freeze measured native seed assets and the approved bounded two-ribbon grid."""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path
import shutil

import numpy as np
from parmed.amber import Rst7

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_umbrella_cv import raw_features

ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
OUT = Path(__file__).resolve().parent
K = np.array([25.0, 50.0, 25.0])


def main() -> None:
    """Select accepted real restart boundaries and retain exact evidence copies."""
    inventory = json.loads((OUT / "seed_inventory.json").read_text())
    preflight = (
        BASE / "analysis/latest122_review_20261129_1424/joint_cv_preflight/inputs"
    )
    corrective = BASE / "analysis/pmf_feature_diagnosis_20261129/corrective"
    for family in ("original", "late"):
        source = preflight / family
        receipt = json.loads((source / "analysis_acceptance.json").read_text())
        csv_path = (
            corrective
            / f"bridge_direct_qdel_controls_azalea/bridge_{family}_d_m115/05_equilibration_1ps_excluded/raw_features.csv"
        )
        if digest(csv_path) != receipt["csv_sha256"]:
            raise ValueError("Copied bridge CSV hash mismatch")
        with csv_path.open() as stream:
            last = list(csv.DictReader(stream))[-1]
        restart = source / "restart.ncrst"
        key = f"bridge_{family}_d_m115/05_equilibration_1ps_excluded/restart.ncrst"
        if digest(restart) != receipt["native_artifacts_sha256"][key]:
            raise ValueError("Copied bridge restart hash mismatch")
        inventory.append(
            dict(
                restart=str(restart),
                acceptance=str(source / "analysis_acceptance.json"),
                csv=str(csv_path),
                owner=last["hg1_owner"],
                q=[float(last[n]) for n in ("q_acyl_A", "q_act_A", "q_del_A")],
            )
        )
    targets = []
    assets = OUT / "seed_assets"
    assets.mkdir(exist_ok=False)
    for ribbon in ("activation", "bridge"):
        for index in range(10):
            act = round(-0.9 + 0.2 * index, 2)
            fraction = index / 9
            center = (
                [-2.35 + 0.5 * fraction, act, -2.70 - 0.45 * fraction]
                if ribbon == "activation"
                else [-0.5, act, -1.15]
            )
            preferred = "13916" if act < 0 else "13905"
            owners = ("13916", "13905") if abs(act) <= 0.3 else (preferred,)
            for owner in owners:
                chosen = min(
                    (r for r in inventory if r["owner"] == owner),
                    key=lambda r: float(np.sum(K * (np.array(r["q"]) - center) ** 2)),
                )
                restart = Path(chosen["restart"])
                seed = Rst7.open(str(restart))
                xyz = np.asarray(seed.coordinates).reshape(-1, 3)
                actual = raw_features(xyz, seed.box)
                q = [float(actual[name]) for name in ("q_acyl", "q_act", "q_del")]
                if not np.allclose(q, chosen["q"], atol=1e-4, rtol=0):
                    raise ValueError(f"Restart and CSV disagree: {restart}")
                owner_atoms = [13905, 13916, 19929]
                nearest = owner_atoms[
                    int(
                        np.argmin(
                            [
                                np.linalg.norm(xyz[a - 1] - xyz[13917 - 1])
                                for a in owner_atoms
                            ]
                        )
                    )
                ]
                if nearest != int(owner):
                    raise ValueError("Restart proton owner mismatch")
                label = f"{ribbon}_{index + 1:02d}_{'OG1' if owner == '13916' else 'Nalpha'}"
                folder = assets / label
                folder.mkdir()
                for src, name in (
                    (restart, "seed.ncrst"),
                    (Path(chosen["acceptance"]), "source_acceptance.json"),
                    (Path(chosen["csv"]), "source_features.csv"),
                ):
                    shutil.copyfile(src, folder / name)
                lineage = dict(
                    hg1_owner=int(owner),
                    original_restart=str(restart),
                    original_restart_sha256=digest(restart),
                    accepted_receipt=str(folder / "source_acceptance.json"),
                    accepted_receipt_sha256=digest(folder / "source_acceptance.json"),
                    native_csv=str(folder / "source_features.csv"),
                    native_csv_sha256=digest(folder / "source_features.csv"),
                    measured_restart_features_A=q,
                    source_boundary_matches_native_csv=True,
                )
                targets.append(
                    dict(
                        label=label,
                        ribbon=ribbon,
                        source_restart=str(folder / "seed.ncrst"),
                        source_restart_sha256=digest(restart),
                        source_features_A=q,
                        feature_names=["q_acyl", "q_act", "q_del"],
                        centers_A=center,
                        force_constants=K.tolist(),
                        source_lineage=lineage,
                        initial_ig=2026112900 + 100 * len(targets),
                        initial_bias_kcal_mol=float(
                            np.sum(K * (np.array(q) - center) ** 2)
                        ),
                        queue_priority=0 if abs(act) <= 0.3 else 1,
                    )
                )
    original = json.loads((corrective / "bridge_plan_azalea.json").read_text())
    runtime = {name: digest(Path(name)) for name in original["runtime_sha256"]}
    plan = dict(
        parent_prepared=str(BASE / "prepared.json"),
        output=str(OUT / "joint_controls"),
        topology=str(BASE / "inputs/system.prmtop"),
        source_mdin=str(BASE / "inputs/source_dimer.mdin"),
        sander=str(Path(original["sander"])),
        environment=original["environment"],
        runtime_sha256=runtime,
        source_manifest={
            str(ROOT / "src/nyl12_covalent" / name): digest(
                ROOT / "src/nyl12_covalent" / name
            )
            for name in ("relay_joint_prepare.py", "relay_joint_runtime.py")
        },
        targets=targets,
        temperature_gate_K=[150.0, 450.0],
        validation=dict(
            status="prepared_not_launched",
            workers=16,
            sampling_converged=False,
            target_grid_approval="lead agent approved PI-authorized bounded28history two ribbons",
            coordinate_order=["q_acyl", "q_act", "q_del"],
            thermal_sigma_A=np.sqrt(0.00198720425864083 * 300 / (2 * K)).tolist(),
            qact_spacing_A=0.2,
            adjacent_act_only_harmonic_intersection_approx=0.196,
            ramp_maximum_center_imposition_energy_kcal_mol=2.0,
            fixed_production_discard_once_ps=5.0,
            rationale="Early ribbon spans observed s.2875→.3125 proton activation; bridge ribbon crosses trapped HG1 branches at qualified native center. Existing2CV qdel ladder supplies potential orthogonal links; global connectivity must be measured.",
            scientific_acceptance_gates=[
                "native process0, finite energies/temperatures, every-step SCC, frozen-exterior/checkpoint geometry accepted",
                "all3native CVs and summed no-half bias parity pass at each retained frame",
                "retain raw chemical state/proton inventories; no permanent owner assignment",
                "fixed5ps production discard once; ramp and5ps equil excluded",
                "mixed2/3CV full overlap network connected and critical neighbor overlaps reported; disconnected results remain conditional",
                "central paired starts assessed for owner transitions, conditional support, time-block and history agreement;15ps completion does not establish convergence",
            ],
        ),
    )
    if len(targets) != 28:
        raise ValueError("Expected approved28histories")
    write_json(OUT / "plan.json", plan)
    queue = [
        t["label"]
        for t in sorted(
            targets,
            key=lambda t: (
                t["queue_priority"],
                abs(t["centers_A"][1]),
                t["ribbon"],
                t["source_lineage"]["hg1_owner"],
            ),
        )
    ]
    write_json(OUT / "queue.json", dict(workers=16, labels=queue))
    logging.info(
        "Prepared plan: %d histories, max initial bias %.3f",
        len(targets),
        max(t["initial_bias_kcal_mol"] for t in targets),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
