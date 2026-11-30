"""Physical activation support with explicit delivery strata and native start pairs."""

import numpy as np
from pathlib import Path

from collection import accepted_stage
from nyl12_covalent.relay_pooled_estimator import KT


def plot_physical(surface: dict, output: Path) -> None:
    """Render supported physical cells without interpolating empty regions.

    Args:
        surface: Exact physical joint support produced by physical_surface.
        output: New deterministic PNG destination.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7, 5), dpi=160)
    FigureCanvasAgg(figure)
    axis = figure.add_subplot(111)
    values = np.array(surface["relative_free_energy_kcal_mol"], dtype=float)
    edge = np.array(surface["edges_A"])
    image = axis.pcolormesh(edge, edge, np.ma.masked_invalid(values), shading="flat")
    occupied = np.array(surface["counts"]) > 0
    ix, iy = np.where(occupied)
    axis.set_xlim(edge[iy.min()], edge[iy.max() + 1])
    axis.set_ylim(edge[ix.min()], edge[ix.max() + 1])
    axis.set_xlabel("q_act (Å)")
    axis.set_ylabel("q_acyl (Å)")
    axis.set_title("Physical joint free energy: sampling diagnostic")
    figure.colorbar(image, ax=axis, label="Relative free energy (kcal/mol)")
    figure.text(
        0.02,
        0.01,
        "Reference: most populated cell; endpoint basins and convergence unresolved",
        fontsize=8,
    )
    figure.tight_layout(rect=(0, 0.04, 1, 1))
    figure.savefig(output)


def physical_surface(q: np.ndarray, lw: np.ndarray) -> dict:
    """Report physical joint probabilities and ESS without relying on path progress.

    Args:
        q: All pooled q_acyl/q_act/q_del samples, including every retained frame.
        lw: Global unbiased MBAR log weights in the identical frame order.

    Returns:
        Fixed-grid physical joint support, delivery strata, and unsupported cells.
    """
    edges = np.linspace(-5, 5, 101)
    if q.shape != (len(lw), 3) or not np.isfinite(q).all():
        raise ValueError("Finite three-coordinate physical samples required")
    if np.any(q[:, :2] < edges[0]) or np.any(q[:, :2] >= edges[-1]):
        raise ValueError("Physical activation grid overflow; retain and review source")
    weights = np.exp(lw - np.max(lw))
    mass = np.histogram2d(q[:, 0], q[:, 1], bins=(edges, edges), weights=weights)[0]
    mass /= weights.sum()
    square = np.histogram2d(q[:, 0], q[:, 1], bins=(edges, edges), weights=weights**2)[
        0
    ]
    sums = mass * weights.sum()
    ess = np.divide(sums**2, square, out=np.zeros_like(mass), where=square > 0)
    counts = np.histogram2d(q[:, 0], q[:, 1], bins=(edges, edges))[0].astype(int)
    free = np.full_like(mass, np.nan)
    observed = mass > 0
    free[observed] = -KT * np.log(mass[observed] / mass.max())
    delivery_edges = np.array([-np.inf, -3, -2, -1, 0, 1, 2, 3, np.inf])
    delivery = np.searchsorted(delivery_edges, q[:, 2], side="right") - 1
    strata = []
    for i in range(len(delivery_edges) - 1):
        use = delivery == i
        joint = np.histogram2d(
            q[use, 0], q[use, 1], bins=(edges, edges), weights=weights[use]
        )[0]
        strata.append(
            dict(
                index=i,
                raw_frames=int(use.sum()),
                joint_mass=(joint / weights.sum()).tolist(),
            )
        )
    if sum(s["raw_frames"] for s in strata) != len(q):
        raise ValueError("Delivery strata silently dropped observations")
    return dict(
        axes=["q_acyl", "q_act"],
        units="Angstrom",
        edges_A=edges.tolist(),
        counts=counts.tolist(),
        mass=mass.tolist(),
        ESS=ess.tolist(),
        relative_free_energy_kcal_mol=np.where(observed, free, None).tolist(),
        reference="Most populated physical grid cell; physical endpoint basins unresolved",
        q_del_edges_A=[None, -3, -2, -1, 0, 1, 2, 3, None],
        q_del_strata=strata,
        sampling_converged=False,
        barrier_claim=False,
        all_retained_frames=len(q),
    )


def native_pairs(
    bound: list[tuple[str, tuple]], horizons: dict, reference: dict
) -> dict:
    """Inspect native HG1 populations and paired starts without censoring states.

    Args:
        bound: Explicit new history IDs and physical native sources.
        horizons: Accepted production prefixes used in the fit.
        reference: Unchanged Hamiltonian, temperature and native diagnostic contract.

    Returns:
        Biased per-history native populations and opposite-start discrepancies.
    """
    histories, pairs = {}, {}
    edges = np.linspace(-5, 5, 101)
    distributions = {}
    for logical, (cfg, row, base) in bound:
        if not row["label"].startswith("activation_"):
            continue
        specs = [s for s in row["stages"] if s["kind"] == "production"][
            : horizons[logical] // 5
        ]
        blocks = [accepted_stage(base, row, spec, reference) for spec in specs]
        rows = [r for b in blocks for r in b["original_rows"]][100:]
        q = np.concatenate([b["values"][:, :3] for b in blocks])[100:]
        owners = np.array([int(r["hg1_owner"]) for r in rows])
        if len(rows) != (horizons[logical] - 5) * 20:
            raise ValueError("Native owner observations/count closure failed")
        histogram = np.histogram(q[:, 1], edges)[0]
        if histogram.sum() != len(rows):
            raise ValueError("Opposite-start q_act histogram overflow")
        distributions[logical] = histogram / histogram.sum()
        conditional = (q[:, 2] < -1) & (
            np.array([float(r["r_c_n"]) for r in rows]) < 1.6
        )
        histories[logical] = dict(
            label=row["label"],
            retained_frames=len(rows),
            hg1_owner_counts={
                str(k): int((owners == k).sum()) for k in np.unique(owners)
            },
            hg1_native_owner_changes=int(np.sum(owners[1:] != owners[:-1])),
            q_quantiles_A=np.quantile(q, [0.05, 0.5, 0.95], axis=0).tolist(),
            r_og1_hg1_quantiles_A=np.quantile(
                [float(r["r_og1_hg1"]) for r in rows], [0.05, 0.5, 0.95]
            ).tolist(),
            r_nalpha_hg1_quantiles_A=np.quantile(
                np.array([float(r["r_og1_hg1"]) for r in rows]) - q[:, 1],
                [0.05, 0.5, 0.95],
            ).tolist(),
            source_lineage=row["source_lineage"],
            delivery_reactant_CN_intact=dict(
                selection="q_del < -1 A and native r_C_N < 1.6 A; explicit diagnostic cutoff",
                retained_frames=int(conditional.sum()),
                q_act_counts=np.histogram(q[conditional, 1], edges)[0].tolist(),
            ),
            retained_5ps_blocks=(horizons[logical] - 5) // 5,
        )
        observables = dict(
            q_act=q[:, 1],
            r_og1_hg1=np.array([float(r["r_og1_hg1"]) for r in rows]),
            r_nalpha_hg1=np.array([float(r["r_og1_hg1"]) for r in rows]) - q[:, 1],
            r_c_og1=np.array([float(r["r_c_og1"]) for r in rows]),
            r_c_n=np.array([float(r["r_c_n"]) for r in rows]),
        )
        histories[logical]["observable_histograms"] = {}
        for name, values in observables.items():
            bins = edges if name == "q_act" else np.linspace(0, 10, 101)
            raw = np.histogram(values, bins)[0]
            if raw.sum() != len(rows):
                raise ValueError("Native comparison observable overflow:" + name)
            histories[logical]["observable_histograms"][name] = dict(
                edges_A=bins.tolist(), counts=raw.tolist()
            )
    by_label = {h["label"]: logical for logical, h in histories.items()}
    for label, logical in by_label.items():
        partner = label.removesuffix("_OG1") + "_Nalpha"
        if label.endswith("_OG1") and partner in by_label:
            other = by_label[partner]
            pairs[label.removesuffix("_OG1")] = dict(
                histories=[logical, other],
                biased_q_act_total_variation=float(
                    0.5 * np.abs(distributions[logical] - distributions[other]).sum()
                ),
                agreement_accepted=False,
                scope="Biased equal-center native distributions; no independence or equilibration claim",
            )
            comparison = {}
            for name, hist in histories[logical]["observable_histograms"].items():
                a = np.array(hist["counts"], float)
                b = np.array(
                    histories[other]["observable_histograms"][name]["counts"], float
                )
                overlap = float(np.minimum(a / a.sum(), b / b.sum()).sum())
                comparison[name] = dict(
                    histogram_overlap=overlap, total_variation=1 - overlap
                )
            pairs[label.removesuffix("_OG1")]["observable_comparisons"] = comparison
    return dict(
        histories=histories,
        pairs=pairs,
        q_act_edges_A=edges.tolist(),
        owner_transitions_required_per_restrained_window=False,
        acceptance_gate="Connected local window overlap and opposite-start agreement including orthogonal geometry; no mandatory within-window proton crossings",
        scientific_acceptance=False,
    )
