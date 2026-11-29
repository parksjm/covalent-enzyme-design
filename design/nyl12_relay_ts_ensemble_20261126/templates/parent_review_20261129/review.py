"""Audit latest fixed-BGP parent support and export one provisional shoulder."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
LATEST = BASE / "analysis/latest122_review_20261129_1424"
OLD = HERE.parent / "peak_bin_review_20261128/retry_native_hosts"
sys.path.insert(0, str(HERE / "source"))
import run_review as native  # noqa: E402
from nyl12_covalent.relay_pooled_estimator import projection  # noqa: E402
from nyl12_covalent.relay_umbrella_projection import project_path  # noqa: E402
from parmed.amber import AmberParm  # noqa: E402


def sha(path: Path) -> str:
    """Return a file digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(name: str, value: object) -> None:
    """Write a new strict JSON evidence record."""
    with (HERE / name).open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def lineage(index: int, info: dict, counts: np.ndarray) -> dict:
    """Reuse source-state selected indices and receipt order for one cached row."""
    state_i = int(np.searchsorted(np.cumsum(counts), index, side="right"))
    offset = int(np.sum(counts[:state_i]))
    state = info["states"][state_i]
    target = state["window_statistics"]["selected_indices"][index - offset]
    prior = 0
    for proof in info["proofs"]:
        if proof["state_id"] != state["state_id"]:
            continue
        receipt_path = Path(proof["path"])
        assert sha(receipt_path) == proof["receipt_sha256"]
        receipt = json.loads(receipt_path.read_text())
        csv_path = next(
            Path(k) for k in proof["source_sha256"] if k.endswith("raw_features.csv")
        )
        assert sha(csv_path) == proof["source_sha256"][str(csv_path)]
        with csv_path.open() as handle:
            for i, raw in enumerate(csv.DictReader(handle)):
                if prior + i != target:
                    continue
                trajectory_key = next(
                    k
                    for k in receipt["native_artifacts_sha256"]
                    if k.endswith("/trajectory.nc")
                )
                trajectory = Path(trajectory_key)
                if not trajectory.is_absolute():
                    trajectory = (
                        Path(
                            json.loads(
                                (receipt_path.parent / "process.json").read_text()
                            )["cwd"]
                        )
                        / "trajectory.nc"
                    )
                if (receipt_path.parent / "trajectory.nc").exists():
                    trajectory = receipt_path.parent / "trajectory.nc"
                return dict(
                    cache_index0based=index,
                    state_id=state["state_id"],
                    window=state["window"],
                    group=state["group"],
                    source_host="geranium"
                    if state["group"] == "geranium_mixing6"
                    else "azalea",
                    source=str(trajectory),
                    source_sha256=receipt["native_artifacts_sha256"][trajectory_key],
                    source_frame1based=int(raw["frame"]),
                    native_time_ps=float(raw["time_ps"]),
                    receipt=str(receipt_path),
                    receipt_sha256=proof["receipt_sha256"],
                    raw=raw,
                )
        prior += i + 1
    raise ValueError("Selected native row absent")


def main() -> None:
    """Audit current support and export one chemically reviewed provisional frame."""
    sources = [
        LATEST / n
        for n in ["weights.npz", "sources.json", "point.json", "analysis_request.json"]
    ]
    sources += list((HERE / "source").glob("*.py")) + [Path(__file__).resolve()]
    write("input_hashes.json", {str(p): sha(p) for p in sources})
    info = json.loads((LATEST / "sources.json").read_text())
    data = np.load(LATEST / "weights.npz")
    q, counts, lw = data["q"], data["counts"], data["logweights"]
    w = np.exp(lw - lw.max())
    w /= w.sum()
    states = np.repeat(np.arange(len(counts)), counts)
    nodes, _ = projection.uniform_nodes(np.array(info["config"]["path_3cv_A"]), 153)
    bgp = np.concatenate(
        [
            projection.smooth_progress(part, nodes, 56.36835607868901)[0]
            for part in np.array_split(q, 40)
        ]
    )
    hard = project_path(q, np.array(info["config"]["path_3cv_A"]))["s"]
    strata = {
        "maximum": (0.675, 0.7),
        "addition_shoulder": (0.4, 0.45),
        "later_shoulder": (0.55, 0.6),
    }
    support = {}
    for name, (lo, hi) in strata.items():
        mask = (bgp >= lo) & (bgp < hi)
        ww = w[mask]
        mass = ww.sum()
        conditional = ww / mass
        by_state = np.bincount(states[mask], weights=conditional, minlength=len(counts))
        support[name] = dict(
            interval=[lo, hi],
            upper_exclusive=True,
            frames=int(mask.sum()),
            global_probability_mass=float(mass),
            weight_ESS=float(1 / np.sum(conditional**2)),
            maximum_single_frame_fraction=float(conditional.max()),
            history_fractions={
                s["state_id"]: float(x)
                for s, x in zip(info["states"], by_state)
                if x > 0
            },
        )
    old = json.loads((OLD / "selection.json").read_text())["selected"]
    acceptance = json.loads((OLD / "acceptance.json").read_text())["templates"]
    audited = []
    for parent, export in zip(old, acceptance, strict=True):
        state_i = next(
            i
            for i, s in enumerate(info["states"])
            if s["state_id"] == parent["state_id"]
        )
        matches = np.flatnonzero(
            (states == state_i) & np.all(q == parent["q3cv_A"], axis=1)
        )
        assert len(matches) == 1
        index = int(matches[0])
        row = lineage(index, info, counts)
        assert (
            row["source_sha256"] == parent["source_sha256"]
            and row["source_frame1based"] == parent["source_frame1based"]
        )
        audited.append(
            dict(
                parent=parent,
                latest_cache_index=index,
                hard_s=float(hard[index]),
                BGP_s=float(bgp[index]),
                latest_conditional_maximum_weight=float(
                    w[index] / w[(bgp >= 0.675) & (bgp < 0.7)].sum()
                )
                if 0.675 <= bgp[index] < 0.7
                else None,
                export=export,
            )
        )
    write("old_parent_audit.json", audited)
    mask = (bgp >= 0.55) & (bgp < 0.6)
    ids = np.flatnonzero(mask)
    ww = w[ids] / w[ids].sum()
    # A physical three-CV actual-frame medoid screens candidates only. Full pocket
    # medoid requalification remains separate; no fabricated coordinates are used.
    costs = cdist(q[ids], q[ids]) @ ww
    order = np.argsort(costs, kind="stable")
    candidates = []
    seen = set()
    for pos in order:
        index = int(ids[pos])
        state_i = int(states[index])
        if state_i in seen:
            continue
        row = lineage(index, info, counts)
        np.testing.assert_array_equal(
            [float(row["raw"][k]) for k in ["q_acyl_A", "q_act_A", "q_del_A"]], q[index]
        )
        row.update(
            BGP_s=float(bgp[index]),
            hard_s=float(hard[index]),
            q3cv_A=q[index].tolist(),
            conditional_weight=float(ww[pos]),
            weighted_3cv_distance_A=float(costs[pos]),
        )
        candidates.append(row)
        seen.add(state_i)
        if len(candidates) == 3:
            break
    write("later_shoulder_candidates.json", candidates)
    write(
        "support.json",
        dict(
            dataset_frames=len(q),
            histories=len(counts),
            coordinate="fixed153-node BGP lambda56.36835607868901; same latest MBAR weights",
            strata=support,
        ),
    )
    selected = candidates[0]
    native.OUT = HERE
    full = native.extract(
        [
            dict(
                source=selected["source"],
                host=selected["source_host"],
                sha256=selected["source_sha256"],
                frames1based=[selected["source_frame1based"]],
            )
        ],
        None,
        "later_shoulder_native",
    )
    top = AmberParm(str(OLD / "inputs/system.prmtop"))
    xyz = full["coordinates"][0]
    box = full["boxes"][0]
    assert abs(float(full["time_ps"][0]) - selected["native_time_ps"]) < 1e-4
    top.coordinates, top.box = xyz, box
    dest = HERE / "later_shoulder_provisional"
    dest.mkdir()
    native.write_restart(dest / "full_protonated_source.ncrst", xyz, box)
    heavy = native.canonical_pdb(top, dest / "complex_heavy.pdb", True)
    atom_map = heavy.pop("atom_map")
    write("later_shoulder_atom_map.json", atom_map)
    protonated = native.canonical_pdb(top, dest / "complex_protonated.pdb", False)
    protonated.pop("atom_map")
    geometry = native.geometry(top, xyz)
    write(
        "later_shoulder_export.json",
        dict(
            selected=selected,
            heavy=heavy,
            protonated=protonated,
            geometry=geometry,
            topology=str(OLD / "inputs/system.prmtop"),
            topology_sha256=sha(OLD / "inputs/system.prmtop"),
            restart_sha256=sha(dest / "full_protonated_source.ncrst"),
            status="Native exact snapshot exported; full restart roundtrip and canonical mapping pass. Independent 3CV/proton inventory and LigandMPNN parser/protection qualification pending. Not an accepted TS.",
        ),
    )
    write(
        "process_acceptance.json",
        dict(
            process_completed=True,
            latest_old_parents_verified=True,
            new_frame_exported=True,
            scientific_acceptance=False,
        ),
    )
    logging.info("Completed %s latest frames and native shoulder export", len(q))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
