"""Explain matched discard profiles with physical-coordinate and lineage support."""

from __future__ import annotations
import csv
import json
import numpy as np
from nyl12_covalent.relay_umbrella_projection import project_path
from prepare_inputs import WORK, SOURCE, BASE, OWNERS, save

TARGET = np.array([-2.0017626443723335, -0.8137761722753188, -2.3827318583904473])


def describe(values: np.ndarray, weights: np.ndarray) -> dict:
    """Return weighted population spread and empirical quantiles, never a CI."""
    order = np.argsort(values, kind="stable")
    cdf = np.cumsum(weights[order]) / weights.sum()
    mean = float(np.average(values, weights=weights))
    return dict(
        mean_A=mean,
        std_population_A=float(
            np.sqrt(np.average((values - mean) ** 2, weights=weights))
        ),
        p10_p50_p90_A=values[order][np.searchsorted(cdf, [0.1, 0.5, 0.9])].tolist(),
    )


def analyze(name: str) -> dict:
    """Inspect exact global-fit weights and physical coordinates without refits."""
    if name == "A":
        folder = SOURCE
        sources = json.loads((folder / "sources.json").read_text())
        cached = np.load(folder / "weights.npz")
        with (
            BASE / "analysis/support_refresh_20261128_evening/retained_rows.csv"
        ).open() as handle:
            rows = list(csv.DictReader(handle))
        owners = {k: np.asarray([int(float(r[k])) for r in rows]) for k in OWNERS}
    else:
        folder = WORK / name
        sources = json.loads((folder / "sources.json").read_text())
        cached = np.load(folder / "weights.npz")
        raw = np.load(folder / "input.npz")
        owners = {k: raw[k] for k in OWNERS}
    states = sources["states"]
    q = cached["q"]
    lw = cached["logweights"]
    counts = cached["counts"]
    history = np.repeat(np.arange(len(states)), counts)
    projection = project_path(q, np.asarray(sources["config"]["path_3cv_A"]))
    edges = np.asarray(sources["config"]["s_bin_edges"])
    centers = (edges[1:] + edges[:-1]) / 2
    bins = np.searchsorted(edges, projection["s"], side="right") - 1
    near = np.all(abs(q - TARGET) <= 0.15, axis=1)
    point = json.loads((folder / "point.json").read_text())
    out = []
    for target in (0.1125, 0.1625, 0.2375, 0.2625, 0.2875, 0.6875):
        b = int(np.argmin(abs(centers - target)))
        mask = bins == b
        indices = np.flatnonzero(mask)
        w = np.exp(lw[mask] - lw[mask].max())
        w /= w.sum()
        h = np.bincount(history[mask], weights=w, minlength=len(states))
        top = np.argsort(h)[-4:][::-1]
        dominant = indices[np.argmax(w)]
        groupfractions = {
            group: float(
                sum(
                    h[i]
                    for i, state in enumerate(states)
                    if state["state_id"].startswith(group + "/")
                )
            )
            for group in sorted({s["state_id"].split("/")[0] for s in states})
        }
        item = dict(
            s=float(centers[b]),
            n=int(mask.sum()),
            pmf_kcal_mol=point["projections"]["hard"]["pmf"][b],
            weight_ESS=float(1 / (w @ w)),
            largest_frame_fraction=float(w.max()),
            history_weight_ESS=float(1 / (h @ h)),
            dominant_lineage=states[int(np.argmax(h))]["state_id"],
            dominant_frame_lineage=states[history[dominant]]["state_id"],
            dominant_lineage_fraction=float(h.max()),
            top_lineages=[
                dict(state=states[i]["state_id"], fraction=float(h[i])) for i in top
            ],
            group_weight_fraction=groupfractions,
            transverse_A=describe(projection["transverse_A"][mask], w),
            dominant_frame_transverse_A=float(projection["transverse_A"][dominant]),
            dominant_frame_q_A=q[dominant].tolist(),
            physical_q_A={
                key: describe(q[mask, i], w)
                for i, key in enumerate(("q_acyl", "q_act", "q_del"))
            },
            owner_fractions={
                key: {
                    str(int(owner)): dict(
                        raw=float(np.mean(owners[key][mask] == owner)),
                        weighted=float(w[owners[key][mask] == owner].sum()),
                    )
                    for owner in np.unique(owners[key][mask])
                }
                for key in OWNERS
            },
            near_qdagger_frames=int(np.sum(near & mask)),
            near_qdagger_conditional_bin_weight=float(w[near[mask]].sum()),
        )
        out.append(item)
    nearhist = np.bincount(history[near], minlength=len(states))
    return dict(
        local_bins=out,
        near_qdagger_frames=int(near.sum()),
        near_qdagger_histories=[
            dict(state=states[i]["state_id"], frames=int(n))
            for i, n in enumerate(nearhist)
            if n
        ],
        initial_q_act=point["projections"]["initial_q_act"],
        physical_q_act=point["projections"]["physical_q_act"],
        physical_q_act_edges_A=np.arange(-2.5, 3.00001, 0.1).tolist(),
        connected=point["connected"],
        scope="Point-weight diagnostics; correlated biased histories; not independent sample counts or CIs",
    )


def main() -> None:
    """Save focused six-bin comparisons and physical phase0 coordinate profiles."""
    result = {name: analyze(name) for name in ("A", "B", "C")}
    save(WORK / "local_bin_diagnostics.json", result)
    table = []
    for name, report in result.items():
        for row in report["local_bins"]:
            table.append(
                dict(
                    variant=name,
                    **{
                        k: row[k]
                        for k in (
                            "s",
                            "n",
                            "pmf_kcal_mol",
                            "weight_ESS",
                            "largest_frame_fraction",
                            "history_weight_ESS",
                            "dominant_lineage",
                            "dominant_lineage_fraction",
                            "dominant_frame_transverse_A",
                            "near_qdagger_frames",
                            "near_qdagger_conditional_bin_weight",
                        )
                    },
                    weighted_median_transverse_A=row["transverse_A"]["p10_p50_p90_A"][
                        1
                    ],
                    new6_weight_fraction=row["group_weight_fraction"].get(
                        "reactant_boundary6", 0
                    ),
                )
            )
    with (WORK / "local_bin_diagnostics.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    main()
