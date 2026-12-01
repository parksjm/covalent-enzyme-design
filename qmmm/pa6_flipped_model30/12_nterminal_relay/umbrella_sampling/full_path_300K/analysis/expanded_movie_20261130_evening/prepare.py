"""Prepare native representatives from the immutable canonical174 PMF pool."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys

import numpy as np

from movie_checks import sha

WORK = Path(__file__).resolve().parent
BASE = WORK.parents[1]
FREEZE = WORK.parent / "expanded_joint_collection_20261130/returned03/checkpoints/first_new_eligible_point_only"
KEYS = ["r_c_og1", "r_c_n", "r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1"]


def extract() -> None:
    """Hash every accepted CSV and preserve exact canonical row identities."""
    source = json.loads((FREEZE / "canonical_sources.json").read_text())
    pool = dict(np.load(FREEZE / "pool.npz"))
    distances, coordinates, records, hashes = [], [], [], {}
    for state in source["states"]:
        history = []
        for outer_proof in source["proofs"]:
            proof = outer_proof.get("native", outer_proof)
            if "native" in outer_proof:
                if proof["window"] != state["state_id"].split("/")[-1]:
                    continue
            elif proof["state_id"] != state["state_id"]:
                continue
            paths = [
                (p, h) for p, h in proof["source_sha256"].items() if p.endswith(".csv")
            ]
            if len(paths) != 1:
                raise ValueError("Expected one accepted CSV per chunk")
            filename, digest = paths[0]
            path = Path(filename)
            if not path.exists():
                path = WORK / "native_metadata" / path.relative_to("/")
            if sha(path) != digest:
                raise ValueError(f"Native CSV identity changed: {path}")
            hashes[filename] = digest
            receipt = proof.get("native_path", proof.get("path", proof.get("receipt")))
            with path.open() as stream:
                for row in csv.DictReader(stream):
                    q = [float(row[k]) for k in ("q_acyl_A", "q_act_A", "q_del_A")]
                    d = [float(row[k]) for k in ("r_c_og1", "r_c_n", "r_og1_hg1")]
                    d += [d[2] - q[1], float(row["r_nleave_hg1"])]
                    history.append(
                        (
                            q,
                            d,
                            dict(
                                state_id=state["state_id"],
                                receipt=receipt,
                                receipt_sha256=proof["receipt_sha256"],
                                source=str(Path(receipt).parent / "trajectory.nc"),
                                source_frame1based=int(row["frame"]),
                                native_time_ps=float(row["time_ps"]),
                            ),
                        )
                    )
        retained = history[100:]
        if len(retained) != state["retained_frames"]:
            raise ValueError("Once-only production discard mismatch")
        for q, d, record in retained:
            record["pool_row0based"] = len(records)
            distances.append(d)
            coordinates.append(q)
            records.append(record)
    np.testing.assert_array_equal(coordinates, pool["q"])
    np.savez_compressed(WORK / "distances.npz", distances=distances)
    (WORK / "row_index.json").write_text(json.dumps(records))
    (WORK / "source_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    (WORK / "extraction_acceptance.json").write_text(
        json.dumps(
            dict(
                accepted=True,
                retained_rows=len(records),
                histories=len(source["states"]),
                all_CVs_exact_canonical_parity=True,
                canonical_sources_sha256=sha(FREEZE / "canonical_sources.json"),
                pool_sha256=sha(FREEZE / "pool.npz"),
                distance_keys=KEYS,
                nalpha_hg1="r_og1_hg1 - q_act_A; checked independently after DCD export",
            ),
            indent=2,
        )
        + "\n"
    )


def select(weights_path: Path) -> None:
    """Select actual samples nearest weighted five-distance bin targets."""
    from nyl12_covalent.relay_pooled_estimator import make_projections
    source = json.loads((FREEZE / "canonical_sources.json").read_text())
    pool = dict(np.load(FREEZE / "pool.npz"))
    pool["s_BGP"] = make_projections(pool["q"], source["config"])["BGP"]["values"]
    d = np.load(WORK / "distances.npz")["distances"]
    weight_file = np.load(weights_path)
    w = np.exp(weight_file["logweights"])
    if w.shape != (len(d),) or not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError("Invalid canonical MBAR weights")
    rows = json.loads((WORK / "row_index.json").read_text())
    old = json.loads((BASE / "vmd_progress/current/manifest.json").read_text())
    first = old["frame_plan"][0]
    matching = [
        i
        for i, r in enumerate(rows)
        if r["state_id"] == first["state_id"]
        and r["source"] == first["source"]
        and r["source_frame1based"] == first["source_frame1based"]
    ]
    if len(matching) != 1:
        raise ValueError("Verified bound E-S source identity absent/ambiguous")
    anchor = matching[0]
    s = pool["s_BGP"]
    edges = np.linspace(0, 1, 41)
    bins = np.minimum(np.searchsorted(edges, s, side="right") - 1, 39)
    medians, selected, scores = [], [], np.zeros(len(d))
    for b in range(40):
        candidates = np.flatnonzero(bins == b)
        if not len(candidates):
            raise ValueError(f"Empty fixed progress bin {b}")
        target = []
        for k in range(5):
            order = candidates[np.argsort(d[candidates, k], kind="stable")]
            target.append(
                float(np.interp(0.5, np.cumsum(w[order]) / w[order].sum(), d[order, k]))
            )
        medians.append(target)
        scores[candidates] = np.sum((d[candidates] - target) ** 2, axis=1)
        eligible = candidates[s[candidates] >= s[anchor]]
        ranked = eligible[np.lexsort((eligible, scores[eligible]))]
        chosen = ranked[:3].tolist()
        if b == bins[anchor]:
            chosen = [anchor] + [i for i in ranked if i != anchor][:2]
        if len(chosen) != 3:
            raise ValueError("Insufficient accepted representatives in fixed bin")
        selected.extend(chosen)
    selected.sort(key=lambda i: (s[i], i))
    if selected[0] != anchor:
        raise ValueError("Actual first physical sample is not bound anchor")
    frames = [
        rows[i]
        | dict(
            output_frame0based=n,
            true_BGP_s=float(s[i]),
            distances_A=d[i].tolist(),
            standardized_squared_distance=float(scores[i]),
        )
        for n, i in enumerate(selected)
    ]
    result = dict(
        frames=frames,
        total_native_rows=len(d),
        selected_count=len(frames),
        weights_path=str(weights_path),
        weights_sha256=sha(weights_path),
        canonical_sources_sha256=sha(FREEZE / "canonical_sources.json"),
        edges=edges.tolist(),
        weighted_medians_A=medians,
        selection="3 native samples/bin nearest conditional weighted five-distance medians; fixed1A scales; explicit previously verified bound E-S frame0 anchor; lower-s samples retained in complete scientific pool, omitted only from illustrative montage",
        complete_source_index="row_index.json",
        previous_bundle=str((BASE / "vmd_progress/current").resolve()),
    )
    (WORK / "selection.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract()
    else:
        select(Path(sys.argv[2]))
