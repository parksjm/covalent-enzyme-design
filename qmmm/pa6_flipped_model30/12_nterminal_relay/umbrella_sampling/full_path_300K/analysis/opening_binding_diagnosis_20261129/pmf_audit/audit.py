"""Audit frozen full-ensemble PMF reference support without refitting or cuts."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / "latest_refresh_20261129_1800"
DISTANCES = ("r_c_og1", "r_c_n", "r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1")


def digest(path: Path) -> str:
    """Return the SHA256 identity of an existing file."""
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()


def write_json(name: str, data: object) -> None:
    """Write strict, reviewable derived JSON."""
    (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def describe(x: np.ndarray, w: np.ndarray) -> dict:
    """Describe all observations with conditional MBAR weighting."""
    order = np.argsort(x)
    cumulative = np.cumsum(w[order]) / w.sum()
    return {
        "weighted_mean": float(np.average(x, weights=w)),
        "raw_min": float(x.min()),
        "raw_max": float(x.max()),
        "weighted_p10_median_p90": np.interp(
            [0.1, 0.5, 0.9], cumulative, x[order]
        ).tolist(),
    }


def main() -> None:
    """Verify cache/source identities and summarize unchanged early BGP bins."""
    sources = json.loads((FROZEN / "sources.json").read_text())
    point = json.loads((FROZEN / "point.json").read_text())
    request = json.loads((FROZEN / "analysis_request.json").read_text())
    acceptance = json.loads((FROZEN / "acceptance.json").read_text())
    fit = np.load(FROZEN / "weights.npz")
    cache = np.load(FROZEN / "reactive_support/frames.npz")
    raw_hashes = json.loads(
        (FROZEN / "reactive_support/native_source_hashes.json").read_text()
    )
    for name in ("sources", "dataset", "selection"):
        suffix = ".npz" if name == "dataset" else ".json"
        assert digest(FROZEN / (name + suffix)) == request[name + "_sha256"]
    for filename, expected in raw_hashes.items():
        assert digest(Path(filename)) == expected, filename
    q, w, s, h = (cache[k] for k in ("q", "weights", "s", "history"))
    np.testing.assert_array_equal(q, fit["q"])
    np.testing.assert_allclose(w, np.exp(fit["logweights"]), rtol=1e-12, atol=0)
    np.testing.assert_array_equal(
        h, np.repeat(np.arange(len(fit["counts"])), fit["counts"])
    )
    edges = np.linspace(0, 1, 41)
    mass, _ = np.histogram(s, edges, weights=w)
    np.testing.assert_allclose(mass, point["projections"]["BGP"]["mass"], atol=1e-14)
    labels = [state["state_id"] for state in sources["states"]]
    groups = [state["group"] for state in sources["states"]]
    bins, contributions, flat = [], [], []
    for b in range(13):
        mask = (s >= edges[b]) & (s < edges[b + 1])
        weights = w[mask]
        ids = np.flatnonzero(mask)
        total = float(weights.sum())
        state_mass = np.bincount(h[mask], weights=weights, minlength=len(labels))
        group_mass = {
            g: float(
                sum(state_mass[i] for i in range(len(labels)) if groups[i] == g) / total
            )
            for g in sorted(set(groups))
        }
        top = int(ids[np.argmax(weights)])
        row = {
            "bin": b,
            "lower": float(edges[b]),
            "upper": float(edges[b + 1]),
            "raw_count": int(mask.sum()),
            "global_mass": total,
            "pmf_kcal_mol": point["projections"]["BGP"]["pmf"][b],
            "weight_ESS_not_temporal_ESS": float(total**2 / (weights @ weights)),
            "max_frame_fraction": float(w[top] / total),
            "max_frame_pool_row": top,
            "max_frame_history": labels[h[top]],
            "group_mass_fractions": group_mass,
            "q_A": {
                name: describe(q[mask, i], weights)
                for i, name in enumerate(("q_acyl", "q_act", "q_del"))
            },
            "distance_A": {
                name: describe(cache[name][mask], weights) for name in DISTANCES
            },
            "proton_owners": {
                name: {
                    str(owner): float(weights[cache[name][mask] == owner].sum() / total)
                    for owner in np.unique(cache[name][mask])
                }
                for name in ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")
            },
            "ES_contact_topology_fraction_not_binding": float(
                weights[cache["ES_contact"][mask]].sum() / total
            ),
        }
        bins.append(row)
        flat.append(
            {
                key: value
                for key, value in row.items()
                if key
                not in ("q_A", "distance_A", "proton_owners", "group_mass_fractions")
            }
        )
        for i in np.flatnonzero(state_mass):
            contributions.append(
                {
                    "bin": b,
                    "state_id": labels[i],
                    "group": groups[i],
                    "raw_count": int(np.count_nonzero(mask & (h == i))),
                    "conditional_mass_fraction": float(state_mass[i] / total),
                }
            )
    movie = []
    for i in (136899, 136449):
        movie.append(
            {
                "pool_row": i,
                "state_id": labels[h[i]],
                "true_bgp": float(s[i]),
                "hard_unbounded": float(cache["hard"][i]),
                "global_weight": float(w[i]),
                "first_bgp_bin_weight_fraction": float(w[i] / mass[0]),
                "q_A": q[i].tolist(),
                "distances_A": {name: float(cache[name][i]) for name in DISTANCES},
            }
        )
    for name, rows in (
        ("early_bins.csv", flat),
        ("history_contributions.csv", contributions),
    ):
        with (HERE / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    write_json(
        "audit.json",
        {
            "observed_utc": datetime.now(timezone.utc).isoformat(),
            "frozen": str(FROZEN),
            "frames": len(q),
            "histories": len(labels),
            "acceptance": acceptance,
            "native_csv_hashes_reverified": len(raw_hashes),
            "inputs_unchanged": True,
            "fit_or_projection_changed": False,
            "early_bins": bins,
            "opening_movie_rows": movie,
            "binding_metrics_available_full_ensemble": False,
            "missing_metrics": [
                "Burgi-Dunitz angle",
                "projected phi",
                "oxyanion-hole distances",
                "substrate-protein contacts",
            ],
            "conclusion": "First BGP cell has retained-amide, protonated-Thr topology; a bound/catalytically oriented ES reference is unvalidated. Extreme movie rows are not weighted population estimates.",
        },
    )
    files = [
        FROZEN / name
        for name in (
            "sources.json",
            "dataset.npz",
            "weights.npz",
            "point.json",
            "acceptance.json",
            "analysis_request.json",
            "selection.json",
            "reactive_support/frames.npz",
            "reactive_support/native_source_hashes.json",
            "source/nyl12_covalent/relay_umbrella_cv.py",
            "source/nyl12_covalent/relay_pooled_estimator.py",
        )
    ]
    native_inputs = {}
    for label in (
        "main57/activation_full_001",
        "attack_tail/attack_tail_05_original_es",
    ):
        proof = next(p for p in sources["proofs"] if p["state_id"] == label)
        parent = Path(proof["path"]).parent
        files.extend([parent / "run.mdin", parent / "umbrella.RST"])
        native_inputs[label] = {
            "run_mdin": str(parent / "run.mdin"),
            "restraint": (parent / "umbrella.RST").read_text(),
        }
    write_json("native_restraint_evidence.json", native_inputs)
    write_json("source_hashes.json", {str(p): digest(p) for p in files})
    logging.info(
        "Verified %d CSV hashes; audited %d frames and 13 early bins",
        len(raw_hashes),
        len(q),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
