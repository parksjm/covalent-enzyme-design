"""Fixed-weight support diagnostics; weight ESS is not independent-time ESS."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from scipy.ndimage import label


def sha(path: Path) -> str:
    """Return a file's SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def effective(weights: np.ndarray) -> float:
    """Return descriptive Kish effective size, or zero for empty support."""
    square = weights @ weights
    return float(weights.sum() ** 2 / square) if square > 0 else 0.0


def support(mask: np.ndarray, data: dict, states: list[dict]) -> dict:
    """Describe conditional mass and raw per-history support without refitting."""
    w, h, q = (data[k][mask] for k in ("weights", "history", "q"))
    mass = w.sum()
    rows = []
    for index in np.unique(h):
        m = h == index
        rows.append(
            {
                "index": int(index),
                "id": states[index]["state_id"],
                "group": states[index]["group"],
                "count": int(m.sum()),
                "mass": float(w[m].sum()),
                "conditional_fraction": float(w[m].sum() / mass),
                "weight_ess": effective(w[m]),
                "raw_q_mean_A": q[m].mean(axis=0).tolist(),
                "owner_counts": {
                    str(owner): int(np.sum(data["hg1_owner"][mask][m] == owner))
                    for owner in (13916, 13905, 19929)
                },
            }
        )
    rows.sort(key=lambda row: row["mass"], reverse=True)
    hw = np.array([r["mass"] for r in rows])
    return {
        "count": int(mask.sum()),
        "mass": float(mass),
        "weight_ess": effective(w),
        "history_count": len(rows),
        "history_weight_ess": effective(hw),
        "maximum_frame_fraction": float(w.max() / mass) if mass > 0 else None,
        "weighted_q_mean_A": np.average(q, weights=w, axis=0).tolist()
        if mass > 0
        else None,
        "owner_fractions": {
            str(owner): float(w[data["hg1_owner"][mask] == owner].sum() / mass)
            if mass > 0
            else None
            for owner in (13916, 13905, 19929)
        },
        "histories": rows,
    }


def histogram1d(
    x: np.ndarray, edges: np.ndarray, weights: np.ndarray | None = None
) -> np.ndarray:
    """Accumulate bins directly to avoid weighted cumulative-subtraction loss."""
    index = np.searchsorted(edges, x, side="right") - 1
    index[x == edges[-1]] = len(edges) - 2
    valid = (index >= 0) & (index < len(edges) - 1)
    return np.bincount(
        index[valid],
        weights=None if weights is None else weights[valid],
        minlength=len(edges) - 1,
    )


def profile(data: dict, mask: np.ndarray, edges: np.ndarray) -> dict:
    """Return unsmoothed BGP-bin native HG1 ownership and support."""
    x, w, owner = (data[k][mask] for k in ("s", "weights", "hg1_owner"))
    counts = histogram1d(x, edges)
    mass = histogram1d(x, edges, w)
    square = histogram1d(x, edges, w**2)
    na = histogram1d(x[owner == 13905], edges, w[owner == 13905])
    raw_na = histogram1d(x[owner == 13905], edges)

    def divide(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return np.divide(a, b, out=np.zeros_like(a, dtype=float), where=b > 0)

    return {
        "edges": edges.tolist(),
        "counts": counts.tolist(),
        "mass": mass.tolist(),
        "weight_ess": divide(mass**2, square).tolist(),
        "Nalpha_fraction": [
            float(v) if n else None
            for v, n in zip(divide(na, mass), counts, strict=True)
        ],
        "raw_Nalpha_fraction": [
            float(v) if n else None
            for v, n in zip(divide(raw_na, counts), counts, strict=True)
        ],
    }


def grid(x: np.ndarray, y: np.ndarray, w: np.ndarray, edges: tuple) -> dict:
    """Return a rectangular histogram's counts, mass, ESS and unshifted density."""
    counts = np.histogram2d(x, y, bins=edges)[0]
    mass = np.histogram2d(x, y, bins=edges, weights=w)[0]
    square = np.histogram2d(x, y, bins=edges, weights=w**2)[0]
    ess = np.divide(mass**2, square, out=np.zeros_like(mass), where=square > 0)
    area = np.diff(edges[0])[:, None] * np.diff(edges[1])[None, :]
    density = mass / area
    return {"counts": counts, "mass": mass, "ess": ess, "density": density}


def connection(counts: np.ndarray, ess: np.ndarray, yedges: np.ndarray) -> list[dict]:
    """Test four-neighbor support connectivity between donor/acceptor CV bands."""
    y = (yedges[:-1] + yedges[1:]) / 2
    results = []
    for mode, array, thresholds in (
        ("raw_count", counts, (1, 5, 10, 20)),
        ("weight_ess", ess, (1, 5, 10, 20)),
    ):
        for threshold in thresholds:
            occupied = array >= threshold
            components, _ = label(occupied)
            left = set(np.unique(components[:, y < -0.5])) - {0}
            right = set(np.unique(components[:, y > 0.5])) - {0}
            crossing = left & right
            results.append(
                {
                    "criterion": mode,
                    "threshold": threshold,
                    "connected_donor_acceptor": bool(crossing),
                    "crossing_components": len(crossing),
                    "shared_cells_supported": int(occupied[:, abs(y) < 0.1].sum()),
                }
            )
    return results


def transitions(data: dict, states: list[dict]) -> dict:
    """Count chronological owner flips and stable five-frame donor exchanges."""
    records = []
    pairs = []
    for index, state in enumerate(states):
        ix = np.flatnonzero(data["history"] == index)
        ix = ix[np.argsort(data["time_ps"][ix])]
        continuous = np.isclose(np.diff(data["time_ps"][ix]), 0.05, atol=1e-7)
        change = (np.diff(data["hg1_owner"][ix]) != 0) & continuous
        positions = np.flatnonzero(change)
        stable = []
        for j in positions:
            before, after = ix[max(0, j - 4) : j + 1], ix[j + 1 : j + 6]
            if len(before) == len(after) == 5:
                if np.all(
                    data["hg1_owner"][before] == data["hg1_owner"][before[-1]]
                ) and np.all(data["hg1_owner"][after] == data["hg1_owner"][after[0]]):
                    stable.append(j)
        end = ix[positions + 1]
        if len(end):
            activation = (data["q"][end, 0] < -0.8) & (data["q"][end, 2] < -1)
            records.append(
                {
                    "id": state["state_id"],
                    "owner_flips": len(end),
                    "activation_flips": int(activation.sum()),
                    "activation_flip_s_range": [
                        float(data["s"][end[activation]].min()),
                        float(data["s"][end[activation]].max()),
                    ]
                    if activation.any()
                    else None,
                    "stable_5frame_flips": len(stable),
                }
            )
            pairs.extend([[int(ix[j]), int(ix[j + 1])] for j in positions])
    return {
        "histories": records,
        "pairs": pairs,
        "frame_spacing_ps": 0.05,
        "stable_definition": "At least five consecutive observations (0.2 ps span) with same nearest owner each side; descriptive biased-history count, not rate.",
    }


def committed_transitions(
    data: dict, states: list[dict], bond: float, dwell_ps: float
) -> dict:
    """Count strict OH↔NH exchanges connecting persistent geometric basins."""
    oh, nh, lh = (data[k] for k in ("r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1"))
    chemical = np.zeros(len(oh), dtype=int)
    chemical[(oh < bond) & (nh > 1.5) & (lh > 1.5)] = 1
    chemical[(nh < bond) & (oh > 1.5) & (lh > 1.5)] = 2
    results = []
    for index, state in enumerate(states):
        ix = np.flatnonzero(data["history"] == index)
        ix = ix[np.argsort(data["time_ps"][ix])]
        time, c = data["time_ps"][ix], chemical[ix]
        breaks = np.r_[
            True, (np.diff(c) != 0) | ~np.isclose(np.diff(time), 0.05, atol=1e-7), True
        ]
        starts = np.flatnonzero(breaks)[:-1]
        stops = np.flatnonzero(breaks)[1:]
        episodes = [
            (lo, hi, c[lo])
            for lo, hi in zip(starts, stops, strict=True)
            if c[lo] and time[hi - 1] - time[lo] >= dwell_ps - 1e-7
        ]
        previous = None
        for lo, hi, owner in episodes:
            if previous is not None and owner != previous[2]:
                begin = previous[1] - 1
                segment = ix[begin : lo + 1]
                q = data["q"][segment]
                intact = (
                    (q[:, 0] < -0.8) & (q[:, 2] < -1) & (data["r_c_n"][segment] < 1.6)
                )
                continuous = np.all(
                    np.isclose(np.diff(time[begin : lo + 1]), 0.05, atol=1e-7)
                )
                if intact.all() and continuous:
                    results.append(
                        {
                            "history": state["state_id"],
                            "from": "OH" if previous[2] == 1 else "NH",
                            "to": "OH" if owner == 1 else "NH",
                            "time_ps": [float(time[begin]), float(time[lo])],
                            "s_range": [
                                float(data["s"][segment].min()),
                                float(data["s"][segment].max()),
                            ],
                            "maximum_min_OH_NH_A": float(
                                np.minimum(oh[segment], nh[segment]).max()
                            ),
                        }
                    )
            previous = (lo, hi, owner)
    return {
        "donor_bond_below_A": bond,
        "other_H_distances_above_A": 1.5,
        "minimum_basin_residence_span_ps": dwell_ps,
        "activation_domain": "qacyl<-.8, qdel<-1 and C-N<1.6 throughout exchange; all adjacent observations separated by0.05ps",
        "count": len(results),
        "history_count": len({r["history"] for r in results}),
        "events": results,
    }
