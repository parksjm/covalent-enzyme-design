"""Direct physical bond-exchange marginal and explicit conditional chemistry."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

from source.geometry import (
    KT,
    normalized_weights,
    summarize_support,
    weighted_quantiles,
)

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[2] / "refresh_20261129"
SAMPLING = HERE.parents[1] / "sampling"
OWNERS = {13916: "OG1", 13905: "Nterm", 19929: "Nsub"}
LOG = logging.getLogger(__name__)


def main() -> None:
    """Use every frozen probability once, retaining counts, nulls and lineage."""
    cached = np.load(FROZEN / "weights.npz")
    q, counts = cached["q"], cached["counts"]
    weights = normalized_weights(cached["logweights"])
    native = np.load(FROZEN / "progress_ordered_diagnostics/distance_arrays.npz")
    masks = np.load(SAMPLING / "chemical_masks.npz")
    sources = json.loads((FROZEN / "sources.json").read_text())["states"]
    state_index = np.repeat(np.arange(len(counts)), counts)
    labels = [state["state_id"] for state in sources]
    for component, name in enumerate(("q_acyl_A", "q_act_A", "q_del_A")):
        if not np.allclose(q[:, component], native[name], rtol=0, atol=1e-6):
            raise ValueError("Native/frozen frame parity failed: " + name)
    owner = native["hg1_owner"].astype(int)
    if set(np.unique(owner)) - set(OWNERS):
        raise ValueError("Unspecified native HG1 donor identity")
    edges = np.round(np.arange(-3.0, 2.20001, 0.1), 8)
    centers = (edges[:-1] + edges[1:]) / 2
    bins = np.searchsorted(edges, q[:, 0], side="right") - 1
    if np.any((bins < 0) | (bins >= len(centers))):
        raise ValueError("Declared complete-coverage physical grid overflow")
    es_mass = float(weights[masks["ES_contact"]].sum())
    if es_mass <= 0:
        raise ValueError("Missing operational E-S basin mass")
    donors = np.column_stack(
        [native[k] for k in ("r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1")]
    )
    order = np.argsort(donors, axis=1)
    sorted_d = np.take_along_axis(donors, order, axis=1)
    resolved = (sorted_d[:, 0] < 1.3) & (sorted_d[:, 1] - sorted_d[:, 0] > 0.15)
    resolved_owner = np.array([13916, 13905, 19929])[order[:, 0]]
    native_owner_parity = bool(np.all(owner == resolved_owner))
    es_hist = np.bincount(
        bins[masks["ES_contact"]],
        weights=weights[masks["ES_contact"]],
        minlength=len(centers),
    )
    product_hist = np.bincount(
        bins[masks["delivered_acyl_contact"]],
        weights=weights[masks["delivered_acyl_contact"]],
        minlength=len(centers),
    )
    mass = np.bincount(bins, weights=weights, minlength=len(centers))
    square = np.bincount(bins, weights=weights**2, minlength=len(centers))
    observed = np.bincount(bins, minlength=len(centers))
    occupied = mass > 0
    free_energy = np.full(len(centers), np.nan)
    free_energy[occupied] = -KT * np.log(mass[occupied] / es_mass)
    ess = np.full(len(centers), np.nan)
    ess[occupied] = mass[occupied] ** 2 / square[occupied]
    records = []
    for i, center in enumerate(centers):
        selected = bins == i
        item = dict(
            center_A=float(center),
            low_A=float(edges[i]),
            high_A=float(edges[i + 1]),
            density_per_A=float(mass[i] / 0.1),
            free_energy_kcal_mol=float(free_energy[i]) if occupied[i] else None,
            **summarize_support(selected, weights, state_index, labels),
        )
        item["native_HG1_owner"] = {}
        item["resolved_HG1_owner"] = {}
        if occupied[i]:
            for atom, name in OWNERS.items():
                for category, use in [
                    ("native_HG1_owner", selected & (owner == atom)),
                    (
                        "resolved_HG1_owner",
                        selected & resolved & (resolved_owner == atom),
                    ),
                ]:
                    support = summarize_support(use, weights, state_index, labels)
                    item[category][name] = dict(
                        conditional_fraction=float(weights[use].sum() / mass[i]),
                        **support,
                    )
            item["resolved_HG1_owner"]["ambiguous_or_unbonded"] = {
                "conditional_fraction": float(
                    weights[selected & ~resolved].sum() / mass[i]
                )
            }
            item["chemical_state_fractions"] = {
                name: float(weights[selected & masks[name]].sum() / mass[i])
                for name in masks.files
            }
            item["q_act_p10_p50_p90_A"] = weighted_quantiles(
                q[selected, 1], weights[selected]
            )
            item["q_del_p10_p50_p90_A"] = weighted_quantiles(
                q[selected, 2], weights[selected]
            )
            item["multiple_HG1_owners_above_10pct"] = (
                sum(
                    v["conditional_fraction"] > 0.1
                    for v in item["native_HG1_owner"].values()
                )
                >= 2
            )
            item["conditional_q_by_owner"] = {}
            for atom, name in OWNERS.items():
                use = selected & (owner == atom)
                if use.any():
                    item["conditional_q_by_owner"][name] = dict(
                        q_act_p10_p50_p90_A=weighted_quantiles(q[use, 1], weights[use]),
                        q_del_p10_p50_p90_A=weighted_quantiles(q[use, 2], weights[use]),
                    )
        records.append(item)
    lo, hi = sorted([int(es_hist.argmax()), int(product_hist.argmax())])
    candidates = np.flatnonzero(
        occupied & (np.arange(len(centers)) >= lo) & (np.arange(len(centers)) <= hi)
    )
    peak = int(candidates[np.argmax(free_energy[candidates])])
    result = {
        "coordinate": "q_acyl=d(C,Nsub)-d(C,OG1), Angstrom",
        "frames": len(q),
        "histories": len(counts),
        "bin_width_A": 0.1,
        "reference": "F(q)=-kT ln[p(q)*0.10A/P_ES]=-kT ln[P(bin)/P_ES]; 300K",
        "ES_contact_mass": es_mass,
        "native_HG1_owner_semantics": "Nearest eligible heteroatom in existing native analysis; unthresholded. Atom13917 HG1;13916 OG1;13905 Nterm;19929 Nsub.",
        "resolved_owner_semantics": "Nearest among OG1/Nterm/Nsub; closest<1.3A and next donor>.15A farther; other entries ambiguous/unbonded",
        "native_vs_three_donor_nearest_parity": native_owner_parity,
        "overflow_frames": 0,
        "overflow_mass": 0.0,
        "weight_sum": float(weights.sum()),
        "uncertainty": "Point estimate only. No new MBAR fit or bootstrap, no borrowed confidence intervals.",
        "ES_modal_q_acyl_A": float(centers[es_hist.argmax()]),
        "delivered_contact_modal_q_acyl_A": float(centers[product_hist.argmax()]),
        "between_contact_modes_maximum": {
            "center_A": float(centers[peak]),
            "free_energy_kcal_mol": float(free_energy[peak]),
            "record_index": peak,
            "qualification": "Descriptive maximum within the interval between operational ES and delivered-contact modal bins; not a validated barrier or optimized reaction coordinate.",
        },
        "branch_flag_rule": "At least two native HG1 owners each exceed10 percent conditional weight; descriptive heuristic, not statistical basin certification.",
        "records": records,
    }
    (HERE / "physical_qacyl_marginal.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    owner_fractions = np.array(
        [
            [
                r["native_HG1_owner"].get(name, {}).get("conditional_fraction", np.nan)
                for name in OWNERS.values()
            ]
            for r in records
        ]
    )
    np.savez_compressed(
        HERE / "physical_qacyl_marginal.npz",
        edges_A=edges,
        centers_A=centers,
        mass=mass,
        density_per_A=mass / 0.1,
        free_energy_kcal_mol=free_energy,
        counts=observed,
        ess=ess,
        native_owner_fractions=owner_fractions,
        owner_atom_ids=np.array(list(OWNERS)),
    )
    LOG.info(
        "All%d frames retained; between-contact-mode descriptive maximum q_acyl=%.2fA,F=%.6fkcal/mol",
        len(q),
        centers[peak],
        free_energy[peak],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
