"""Derived-only exact-data support audit of direct hard-progress peak."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import logging
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pymbar import MBAR
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[2]
A = (
    ROOT
    / "qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/umbrella_sampling/analysis/current55ps_20261201"
)
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(A / "source/src"))
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies  # noqa: E402
from nyl12_covalent.relay_umbrella_projection import project_path  # noqa: E402


def main() -> None:
    """Refit native biases once and preserve quantitative projection diagnostics."""
    hashes = {}

    def read(path: Path) -> dict:
        hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        return json.loads(path.read_text())

    point = read(A / "point.json")
    ci = read(A / "ci200.json")
    early = read(A / "early_half.json")
    late = read(A / "late_half.json")
    allprefix = read(A / "all_accepted_prefixes.json")
    diagnosis = read(A / "diagnosis.json")
    cfg, primary = point["config"], point["primary"]
    keys = [
        "q_acyl",
        "q_act",
        "q_del",
        "r_c_n",
        "r_c_og1",
        "r_og1_hg1",
        "r_nalpha_hg1",
        "r_nleave_hg1",
        "hg1_owner",
        "time_ps",
    ]
    chunks = []
    for window in cfg["windows"]:
        rows = []
        for block in range(2, 12):
            file = (
                A.parent
                / "fixed_burnin_20261126/augmented"
                / window["label"]
                / f"03_production_block_{block:02d}_5ps/observables.csv"
            )
            hashes[str(file)] = hashlib.sha256(file.read_bytes()).hexdigest()
            with file.open() as stream:
                rows.extend(
                    [[float(r[k]) for k in keys] for r in csv.DictReader(stream)]
                )
        chunks.append(np.array(rows))
    values = np.concatenate(chunks)
    counts = np.array([len(chunk) for chunk in chunks])
    assert np.array_equal(counts, primary["N_k"])
    history = np.repeat(np.arange(len(counts)), counts)
    q = values[:, :3]
    projection = project_path(q, np.array(cfg["path_3cv_A"]))
    s = projection["s"]
    features = dict(zip(("q_acyl", "q_act", "q_del"), q.T, strict=True))
    features["q_h"] = q[:, 1] + q[:, 2]
    kt = 0.00198720425864083 * cfg["temperature_K"]
    reduced = (
        cross_bias_energies(
            features, [RelayBiasWindow(**w["bias"]) for w in cfg["windows"]]
        )
        / kt
    )
    fit = MBAR(reduced, counts, verbose=False, solver_protocol="robust")
    lw = -logsumexp(np.log(counts)[:, None] + fit.f_k[:, None] - reduced, axis=0)
    lw -= logsumexp(lw)
    edges = np.array(primary["edges"])
    centers = np.array(primary["centers"])
    bins = np.searchsorted(edges, s, side="right") - 1
    mass = np.array([np.exp(logsumexp(lw[bins == i])) for i in range(len(centers))])
    pmf = np.full(len(mass), np.nan)
    occupied = mass > 0
    pmf[occupied] = -kt * np.log(mass[occupied] / np.diff(edges)[occupied])
    ref = np.argmin(abs(centers - cfg["fixed_reference_s"]))
    pmf -= pmf[ref]
    original = np.array(primary["pmf_kcal_mol"], float)
    parity = float(np.nanmax(abs(pmf - original)))
    assert parity < 1e-6, parity
    peak = np.nanargmax(np.where((centers >= 0) & (centers <= 1), pmf, np.nan))
    path = np.array(cfg["path_3cv_A"])
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    corners = arc / arc[-1]
    corner_id = np.argmin(abs(s[:, None] - corners[None, :]), axis=1)
    exact_corner = abs(s - corners[corner_id]) < 1e-12
    reports = []
    for i in range(max(0, peak - 3), peak + 4):
        mask = bins == i
        ids = np.flatnonzero(mask)
        z = np.exp(lw[mask] - logsumexp(lw[mask]))
        hmass = np.bincount(history[mask], weights=z, minlength=len(counts))
        contributors = np.argsort(hmass)[::-1]
        own = values[mask, 8].astype(int)
        means = {k: float(np.dot(z, values[mask, j])) for j, k in enumerate(keys[:8])}
        top = ids[np.argsort(z)[-5:][::-1]]
        reports.append(
            dict(
                bin_zero_based=int(i),
                plotted_point_one_based=int(i + 1),
                s=float(centers[i]),
                bounds=edges[i : i + 2].tolist(),
                pmf=float(pmf[i]),
                probability_mass=float(mass[i]),
                density=float(mass[i] / np.diff(edges)[i]),
                raw_frames=int(mask.sum()),
                weight_ess=float(1 / sum(z * z)),
                max_frame_fraction=float(z.max()),
                contributing_histories=int(sum(hmass > 0)),
                history_weight_ess=float(1 / sum(hmass * hmass)),
                max_history_fraction=float(hmass.max()),
                histories=[
                    dict(
                        window=cfg["windows"][j]["label"],
                        fraction=float(hmass[j]),
                        frames=int(sum(history[mask] == j)),
                    )
                    for j in contributors
                    if hmass[j] > 1e-5
                ],
                owner_weight_fractions={
                    str(owner): float(z[own == owner].sum()) for owner in np.unique(own)
                },
                weighted_mean_A=means,
                q_5_50_95=np.percentile(q[mask], [5, 50, 95], axis=0).tolist(),
                early_pmf=early["pmf_kcal_mol"][i],
                late_pmf=late["pmf_kcal_mol"][i],
                ci95=[ci["lower_95_kcal_mol"][i], ci["upper_95_kcal_mol"][i]],
                exact_corner_frames=int(sum(exact_corner[mask])),
                exact_corner_weight_fraction=float(sum(z[exact_corner[mask]])),
                transverse_median_A=float(np.median(projection["transverse_A"][mask])),
                top_frames=[
                    dict(
                        window=cfg["windows"][history[j]]["label"],
                        time_ps=float(values[j, 9]),
                        q=q[j].tolist(),
                        hg1_owner=int(values[j, 8]),
                        distances=dict(
                            zip(keys[3:8], values[j, 3:8].tolist(), strict=True)
                        ),
                    )
                    for j in top
                ],
            )
        )
    helper = (
        ROOT
        / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/fixed_burnin_20261126/projection_sensitivity_20261126/projection.py"
    )
    hashes[str(helper)] = hashlib.sha256(helper.read_bytes()).hexdigest()
    spec = importlib.util.spec_from_file_location("existing_projection", helper)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    nodes, length = module.uniform_nodes(path, 153)
    smooth, gradients = module.smooth_progress(q, nodes, 56.36835607868901)
    sh = module.local_histogram(smooth, lw, edges)
    sy = -kt * np.array(sh["logdensity"], float)
    sy -= sy[ref]
    selected = (bins >= peak - 1) & (bins <= peak + 1)
    twenty = next(j for j, w in enumerate(cfg["windows"]) if w["label"] == "window_020")
    order = diagnosis["ordered_windows"]
    half_max = {
        name: dict(
            s=float(
                centers[
                    np.nanargmax(
                        np.where(
                            (centers >= 0) & (centers <= 1),
                            np.array(report["pmf_kcal_mol"], float),
                            np.nan,
                        )
                    )
                ]
            ),
            maximum=float(
                np.nanmax(
                    np.where(
                        (centers >= 0) & (centers <= 1),
                        np.array(report["pmf_kcal_mol"], float),
                        np.nan,
                    )
                )
            ),
        )
        for name, report in [
            ("early", early),
            ("late", late),
            ("allprefix", allprefix["primary"]),
        ]
    }
    report = dict(
        parity_max_abs_kcal_mol=parity,
        frames=len(q),
        peak_bin_zero_based=int(peak),
        peak_s=float(centers[peak]),
        peak_point_one_based=int(peak + 1),
        native_window020=dict(
            progress_rank_one_based=order.index("window_020") + 1,
            median_s=float(np.median(s[history == twenty])),
            bias=cfg["windows"][twenty]["bias"],
        ),
        physical_rank20_native_id=order[19],
        plotted_point20=dict(s=float(centers[19]), pmf=float(pmf[19])),
        bins=reports,
        half_and_allprefix_maxima=half_max,
        allprefix_horizons=allprefix["horizons_ps"],
        ci_disconnected=ci["disconnected_replicates"],
        corner_progress=corners.tolist(),
        peak_nearest_corner=float(corners[np.argmin(abs(corners - centers[peak]))]),
        smooth_diagnostic=dict(
            method="Existing BGP implementation;153uniformnodes;lambda56.36835607868901 inverse A2; sensitivity only, no primary change",
            own_reference_s=float(centers[ref]),
            peak_region_hard_s_range=[
                float(s[selected].min()),
                float(s[selected].max()),
            ],
            same_frames_smooth_range=[
                float(smooth[selected].min()),
                float(smooth[selected].max()),
            ],
            peak_region_smooth_gradient_norm_percentile=np.percentile(
                np.linalg.norm(gradients[selected], axis=1), [5, 50, 95]
            ).tolist(),
            centers=centers.tolist(),
            pmf=module.__dict__.get(
                "nullable", lambda x: [float(v) if np.isfinite(v) else None for v in x]
            )(sy),
        ),
        source_hashes=hashes,
        caveats=[
            "Kish ESS measures weight concentration, not independent time samples or hidden-state equilibrium.",
            "BGP coordinate-dependent density differs legitimately; coordinate sensitivity cannot alone establish artifact.",
            "No new biased centers, no smoothing/interpolation of data, no samples excluded.",
        ],
    )
    (OUT / "diagnosis.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), layout="constrained")
    axes[0].plot(centers, pmf, "o-", ms=3, label="hard55ps")
    axes[0].plot(centers, np.array(early["pmf_kcal_mol"], float), label="early25ps")
    axes[0].plot(centers, np.array(late["pmf_kcal_mol"], float), label="late25ps")
    axes[0].plot(centers, sy, label="BGP sensitivity")
    axes[0].set(
        xlabel="Named progress coordinate",
        ylabel="Own reference PMF [kcal/mol]",
        xlim=(0.3, 0.52),
    )
    axes[0].legend(fontsize=8)
    axes[1].scatter(
        q[selected, 1], q[selected, 2], c=s[selected], s=4, cmap="viridis", alpha=0.5
    )
    axes[1].set(
        xlabel="q_act [A]", ylabel="q_del [A]", title="Frames in peak and adjacent bins"
    )
    for item in reports:
        axes[2].bar(item["s"], item["max_history_fraction"], width=0.019, alpha=0.6)
    axes[2].set(
        xlabel="Hard progress",
        ylabel="Largest history mass fraction",
        ylim=(0, 1),
        title="History concentration",
    )
    fig.suptitle(
        "Direct55ps peak support audit; conditional ensembles; no convergence claim"
    )
    fig.savefig(OUT / "diagnostic.png", dpi=170)
    logging.info("Peak %s; parity %.3g; files %s", report["peak_s"], parity, OUT)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
