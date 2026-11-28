"""Summarize frozen support without refitting or altering simulations."""

from __future__ import annotations
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from nyl12_covalent.relay_umbrella_projection import project_path

WORK = Path(__file__).resolve().parent
ANALYSIS = WORK.parent
CHECKPOINTS = {
    "baseline70": ANALYSIS / "review_20261128_01/checkpoint_001_main70ps_supplement43",
    "current80": ANALYSIS
    / "main100_continuation_20261127/current_ext100/checkpoint_062_main80ps_supplement43",
}


def quantiles(values: np.ndarray, weights: np.ndarray) -> list[float]:
    """Return weighted empirical 10/50/90 percentiles."""
    order = np.argsort(values, kind="stable")
    cumulative = np.cumsum(weights[order]) / weights.sum()
    return values[order][np.searchsorted(cumulative, [0.1, 0.5, 0.9])].tolist()


def analyze(folder: Path) -> dict:
    """Return point-weight diagnostics with explicit conditional interpretation."""
    sources = json.loads((folder / "sources.json").read_text())
    point = json.loads((folder / "point.json").read_text())
    data = np.load(folder / "weights.npz")
    states = sources["states"]
    state_index = np.repeat(np.arange(len(states)), data["counts"])
    projection = project_path(data["q"], np.asarray(sources["config"]["path_3cv_A"]))
    edges = np.asarray(sources["config"]["s_bin_edges"])
    centers = (edges[1:] + edges[:-1]) / 2
    bins = np.searchsorted(edges, projection["s"], side="right") - 1
    groups = sorted({s["state_id"].split("/")[0] for s in states})
    inventory = {}
    for group in groups:
        ids = [i for i, s in enumerate(states) if s["state_id"].startswith(group + "/")]
        inventory[group] = {
            "histories": len(ids),
            "horizons_ps": dict(
                Counter(str(states[i]["production_horizon_ps"]) for i in ids)
            ),
            "retained_frames": int(data["counts"][ids].sum()),
        }
    local = []
    for target in (0.1625, 0.2625, 0.2875, 0.6875, 1.0125, 1.0875):
        b = int(np.argmin(abs(centers - target)))
        mask = bins == b
        if not mask.any():
            continue
        w = np.exp(data["logweights"][mask] - data["logweights"][mask].max())
        w /= w.sum()
        h = np.bincount(state_index[mask], weights=w, minlength=len(states))
        top = np.argsort(h)[-4:][::-1]
        local.append(
            {
                "s": float(centers[b]),
                "n": int(mask.sum()),
                "weight_ESS": float(1 / (w @ w)),
                "max_frame_fraction": float(w.max()),
                "history_weight_ESS": float(1 / (h @ h)),
                "top_histories": [
                    {"state": states[i]["state_id"], "fraction": float(h[i])}
                    for i in top
                ],
                "group_weight_fraction": {
                    g: float(
                        sum(
                            h[i]
                            for i, s in enumerate(states)
                            if s["state_id"].startswith(g + "/")
                        )
                    )
                    for g in groups
                },
                "physical_q_A_p10_p50_p90": {
                    k: quantiles(data["q"][mask, j], w)
                    for j, k in enumerate(("q_acyl", "q_act", "q_del"))
                },
                "transverse_A_p10_p50_p90": quantiles(
                    projection["transverse_A"][mask], w
                ),
                "pmf_kcal_mol": point["projections"]["hard"]["pmf"][b],
            }
        )
    overlap = np.asarray(point["overlap"])
    # Maximum spanning tree: its weakest accepted edges bound global connectivity.
    parent = list(range(len(states)))

    def root(i: int) -> int:
        """Find current union-find component."""
        while parent[i] != i:
            i = parent[i]
        return i

    candidates = sorted(
        (
            (float(min(overlap[i, j], overlap[j, i])), i, j)
            for i in range(len(states))
            for j in range(i)
        ),
        reverse=True,
    )
    tree = []
    for strength, i, j in candidates:
        ri, rj = root(i), root(j)
        if ri != rj:
            parent[ri] = rj
            tree.append(
                {
                    "strength_min_direction": strength,
                    "left": states[i]["state_id"],
                    "right": states[j]["state_id"],
                }
            )
        if len(tree) == len(states) - 1:
            break
    return {
        "inventory": inventory,
        "connected_reported": point["connected"],
        "inherited_CI_gate_metadata": point["CI_gate"],
        "actual_two_5ps_block_count_gate": bool(
            np.all(data["counts"] >= 200) and np.all(data["counts"] % 100 == 0)
        ),
        "local_bins": local,
        "weakest_maximum_spanning_tree_edges": tree[-8:],
        "conditional_weight_warning": "Group weights describe contribution in this fit; they are not leave-group-out sensitivity or independent sample counts.",
    }


def main() -> None:
    """Write compact authoritative JSON and comparison CSV."""
    result = {key: analyze(value) for key, value in CHECKPOINTS.items()}
    temporal = {}
    for horizon in (65, 70, 75, 80):
        path = (
            ANALYSIS
            / f"main100_continuation_20261127/evidence/fixed_{horizon}ps_analysis.json"
        )
        report = json.loads(path.read_text())
        primary = report["primary"]
        entry = {
            "main_only_maximum_kcal_mol": max(
                x for x in primary["pmf_kcal_mol"] if x is not None
            ),
            "sensitivity": {},
            "bootstrap": {},
        }
        for key, item in report["sensitivity"].items():
            entry["sensitivity"][key] = (
                {
                    "maximum_kcal_mol": max(
                        x for x in item["pmf_kcal_mol"] if x is not None
                    )
                }
                if "pmf_kcal_mol" in item
                else item
            )
        for key, item in report["bootstrap"].items():
            entry["bootstrap"][key] = {
                k: v
                for k, v in item.items()
                if k not in ("lower_95_kcal_mol", "upper_95_kcal_mol")
            }
        temporal[str(horizon)] = entry
    result["original57_temporal"] = temporal
    (WORK / "support_summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    with (WORK / "local_support_comparison.csv").open("w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=(
                "checkpoint",
                "s",
                "n",
                "weight_ESS",
                "max_frame_fraction",
                "history_weight_ESS",
                "pmf_kcal_mol",
            ),
        )
        writer.writeheader()
        for key in CHECKPOINTS:
            for row in result[key]["local_bins"]:
                writer.writerow(
                    {
                        "checkpoint": key,
                        **{k: row[k] for k in writer.fieldnames if k != "checkpoint"},
                    }
                )


if __name__ == "__main__":
    main()
