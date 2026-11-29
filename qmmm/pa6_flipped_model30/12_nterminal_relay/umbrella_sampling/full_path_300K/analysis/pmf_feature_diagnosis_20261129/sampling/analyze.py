"""Diagnose frozen relay-US feature chemistry without refitting or launching MD."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import logging
from collections import defaultdict
from pathlib import Path

import numpy as np

from metrics import (
    chemical_masks,
    correlation,
    histogram_intersection,
    weighted_summary,
)
from nyl12_covalent.relay_umbrella_projection import project_path

WORK = Path(__file__).resolve().parent
FROZEN = WORK.parent.parent / "refresh_20261129"
LOG = logging.getLogger(__name__)
EXTRA = (
    "r_nalpha_h1",
    "r_nalpha_h2",
    "cn_nalpha_hpool",
    "cn_nleave_hpool",
    "cn_og1_hpool",
)


def sha256(path: Path) -> str:
    """Hash an input artifact using a bounded-memory stream."""
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write(name: str, data: object) -> None:
    """Persist authoritative finite JSON in this analysis directory."""
    (WORK / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def native_inventory(sources: dict, q: np.ndarray) -> tuple[dict, list, dict]:
    """Read hashed native rows, then apply each frozen history's exact selection."""
    proofs = defaultdict(list)
    for proof in sources["proofs"]:
        proofs[proof["state_id"]].append(proof)
    extra = {k: [] for k in EXTRA}
    records, hashes = [], {}
    owner_vectors, owner_ids = [], None
    for state in sources["states"]:
        rows = []
        for proof in proofs[state["state_id"]]:
            name = next(k for k in proof["source_sha256"] if k.endswith(".csv"))
            path = Path(name)
            actual = sha256(path)
            if actual != proof["source_sha256"][name]:
                raise ValueError(f"Native source mismatch: {path}")
            hashes[name] = actual
            with path.open(newline="") as stream:
                rows.extend((row, name) for row in csv.DictReader(stream))
        selected = [rows[j] for j in state["window_statistics"]["selected_indices"]]
        native_q = np.array(
            [
                [float(row[k]) for k in ("q_acyl_A", "q_act_A", "q_del_A")]
                for row, _ in selected
            ]
        )
        offset = len(records)
        if not np.allclose(native_q, q[offset : offset + len(selected)], atol=1e-6):
            raise ValueError(f"Native/frozen coordinate mismatch: {state['state_id']}")
        for j, (row, name) in enumerate(selected):
            for k in EXTRA:
                extra[k].append(float(row[k]))
            owners = json.loads(row["hydrogen_owners"])
            keys = sorted(owners, key=int)
            if owner_ids is None:
                owner_ids = keys
            if keys != owner_ids:
                raise ValueError("Tracked hydrogen inventory changed")
            owner_vectors.append([owners[k]["owner"] for k in keys])
            records.append(
                dict(
                    source=name,
                    frame=int(row["frame"]),
                    time_ps=float(row["time_ps"]),
                    production_time_ps=5.05 + 0.05 * j,
                )
            )
        LOG.info("Native parity: %s / %d frames", state["state_id"], len(selected))
    extra = {k: np.array(v) for k, v in extra.items()}
    extra["tracked_hydrogen_owners"] = np.array(owner_vectors)
    extra["tracked_hydrogen_ids"] = np.array(owner_ids, dtype=int)
    return extra, records, hashes


def main() -> None:
    """Retain exact weights/projection while measuring support and mixing."""
    sources = json.loads((FROZEN / "sources.json").read_text())
    frozen = np.load(FROZEN / "weights.npz")
    q, counts, lw = [frozen[k] for k in ("q", "counts", "logweights")]
    a = dict(np.load(FROZEN / "progress_ordered_diagnostics/distance_arrays.npz"))
    s = project_path(q, np.array(sources["config"]["path_3cv_A"]))["s"]
    edges = np.array(sources["config"]["s_bin_edges"])
    bins = np.searchsorted(edges, s, side="right") - 1
    offsets = np.r_[0, np.cumsum(counts)]
    history = np.repeat(np.arange(len(counts)), counts)
    weights = np.exp(lw)
    mask = chemical_masks(a)
    np.savez_compressed(WORK / "chemical_masks.npz", **mask)
    write(
        "mask_manifest.json",
        dict(
            definition="Nearest HG1 donor among OG,Nterm,Nsub; "
            "distance<1.3A and next donor>0.15A farther; C-OG/C-N contact cutoff1.8A",
            masks_sha256=sha256(WORK / "chemical_masks.npz"),
            frozen_weights_sha256=sha256(FROZEN / "weights.npz"),
        ),
    )
    extra, records, native_hashes = native_inventory(sources, q)
    a.update({k: v for k, v in extra.items() if v.ndim == 1 and len(v) == len(q)})
    np.savez_compressed(WORK / "native_extra_arrays.npz", **extra)
    observables = [k for k in a if k.startswith("r_") or k.startswith("q_")]
    feature_rows = []
    for mid in (
        0.0625,
        0.0875,
        0.1125,
        0.1625,
        0.2625,
        0.2875,
        0.3125,
        0.3375,
        0.5125,
        0.5375,
        0.5625,
        0.5875,
        0.6875,
    ):
        b = int(np.argmin(abs((edges[:-1] + edges[1:]) / 2 - mid)))
        selected = bins == b
        w = weights[selected] / weights[selected].sum()
        per_history = np.bincount(history[selected], weights=w, minlength=len(counts))
        indexes = np.flatnonzero(selected)
        top = indexes[np.argsort(w)[-10:][::-1]]
        feature_rows.append(
            dict(
                s=mid,
                raw_frames=int(selected.sum()),
                contact_inventory={
                    k: float(w[v[selected]].sum()) for k, v in mask.items()
                },
                observables={
                    k: weighted_summary(a[k][selected], w) for k in observables
                },
                top_histories=[
                    dict(
                        state_id=sources["states"][j]["state_id"],
                        weight_fraction=float(per_history[j]),
                    )
                    for j in np.argsort(per_history)[-6:][::-1]
                ],
                top_frames=[
                    dict(
                        global_index=int(j),
                        state_id=sources["states"][history[j]]["state_id"],
                        weight_fraction=float(weights[j] / weights[selected].sum()),
                        **records[j],
                    )
                    for j in top
                ],
            )
        )
    write("features.json", feature_rows)
    sensitivity = []
    for bond, proton in itertools.product((1.7, 1.8, 1.9), (1.2, 1.3, 1.4)):
        sensitivity.append(
            dict(
                bond_cutoff_A=bond,
                proton_cutoff_A=proton,
                integrated_unbiased_population={
                    k: float(weights[v].sum() / weights.sum())
                    for k, v in chemical_masks(a, bond, proton).items()
                },
            )
        )
    write("basin_population_sensitivity.json", sensitivity)
    windows = []
    for j, state in enumerate(sources["states"]):
        sl = slice(offsets[j], offsets[j + 1])
        obs = {}
        for k in observables:
            x = a[k][sl]
            obs[k] = dict(
                mean=float(x.mean()),
                p10=float(np.quantile(x, 0.1)),
                median=float(np.median(x)),
                p90=float(np.quantile(x, 0.9)),
                first5ps_mean=float(x[:100].mean()),
                last5ps_mean=float(x[-100:].mean()),
                **correlation(x),
            )
        inv = extra["tracked_hydrogen_owners"][sl]
        windows.append(
            dict(
                state_id=state["state_id"],
                center=state["bias"]["centers_A"],
                median_s=float(np.median(s[sl])),
                observables=obs,
                contact_state_raw_fraction={
                    k: float(v[sl].mean()) for k, v in mask.items()
                },
                tracked_H_owner_changes=int(np.any(inv[1:] != inv[:-1], axis=1).sum()),
                qdel_far_fraction=float((q[sl, 2] < -1.8).mean()),
                qdel_near_fraction=float((q[sl, 2] > -1.5).mean()),
            )
        )
    write("windows.json", windows)
    pairs = []
    for i, j in itertools.combinations(range(len(counts)), 2):
        si, sj = sources["states"][i], sources["states"][j]
        if si["bias"] != sj["bias"]:
            continue
        x, y = q[offsets[i] : offsets[i + 1]], q[offsets[j] : offsets[j + 1]]
        pairs.append(
            dict(
                left=si["state_id"],
                right=sj["state_id"],
                center=si["bias"]["centers_A"],
                fitted_offset_difference_kT=float(frozen["f_k"][i] - frozen["f_k"][j]),
                qdel_histogram_intersection={
                    str(width): histogram_intersection(x[:, 2], y[:, 2], width)
                    for width in (0.05, 0.1, 0.2)
                },
                median_q_left=np.median(x, axis=0).tolist(),
                median_q_right=np.median(y, axis=0).tolist(),
            )
        )
    write("same_bias_pairs.json", pairs)
    owners = extra["tracked_hydrogen_owners"]
    write(
        "tracked_H_inventory.json",
        [
            dict(
                hydrogen=int(h),
                owners=[
                    dict(
                        atom_id=int(o),
                        raw_count=int((owners[:, j] == o).sum()),
                        unbiased_population=float(
                            weights[owners[:, j] == o].sum() / weights.sum()
                        ),
                    )
                    for o in np.unique(owners[:, j])
                ],
            )
            for j, h in enumerate(extra["tracked_hydrogen_ids"])
        ],
    )
    hashes = {
        str(FROZEN / name): sha256(FROZEN / name)
        for name in (
            "sources.json",
            "dataset.npz",
            "weights.npz",
            "point.json",
            "progress_ordered_diagnostics/distance_arrays.npz",
        )
    }
    hashes.update(
        {
            str(WORK / name): sha256(WORK / name)
            for name in ("analyze.py", "metrics.py", "test_metrics.py")
        }
    )
    write("source_hashes.json", dict(inputs=hashes, native_csv=native_hashes))
    write(
        "acceptance.json",
        dict(
            process_complete=True,
            native_parity=True,
            frames=len(q),
            histories=len(counts),
            sampling_converged=False,
            new_MBAR_refits=0,
            new_MD_launches=0,
            frozen_inputs_changed=False,
            missing_observables=[
                "water geometry",
                "attack angles",
                "all54 QM H contacts",
            ],
            caveat="Population integration is distinct from projected PMF density height; "
            "single-basin ACF does not certify transitions between unsampled modes.",
        ),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
