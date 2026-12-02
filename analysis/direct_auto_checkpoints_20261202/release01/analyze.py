"""Exact qualified55 statistics at an explicitly exported DIRECT horizon."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from contracts import BASE, digest, verify_bundle, verify_release, write
from bundle import load

sys.path.insert(0, str(BASE / "source/src"))
from nyl12_covalent.fixed_us_statistics import fit_fixed_data  # noqa: E402
from nyl12_covalent.relay_fixed_pmf import contiguous_bootstrap  # noqa: E402


def analyze(bundle: Path, output: Path, horizon: int) -> None:
    """Fit exact native point/overlap, chronological halves,2005ps block refits."""
    verify_release()
    verify_bundle(bundle)
    metadata = json.loads((bundle / "export_acceptance.json").read_text())
    if metadata["horizon_ps"] != horizon:
        raise ValueError("Requested horizon differs from native bundle")
    output.mkdir(exist_ok=False)
    write(
        output / "state.json",
        dict(
            phase="loading_qualified_native_bundle",
            observed_utc=datetime.now(timezone.utc).isoformat(),
        ),
    )
    cfg, blocks, sources = load(bundle)
    write(output / "source_manifest.json", sources)
    logging.info(
        "Exact qualified point fit horizon%d; all63 histories; once5psdiscard", horizon
    )
    fit, arguments, summaries = fit_fixed_data(cfg, blocks, 5, horizon)
    if (
        not fit["connected"]
        or sum(arguments[1]) != metadata["expected_retained_frames"]
    ):
        raise ValueError("Point disconnected or retained frame identity differs")
    write(
        output / "point.json",
        dict(
            primary=fit,
            window_selection=summaries,
            config=cfg,
            horizon_ps=horizon,
            discard_ps=5,
            projection="hard extended-polyline; NOT BGP",
            chemistry="Direct-NEB-seeded mixed proton channels, all retained",
            ci_status="pending200fresh5ps-blockrefits",
            sampling_converged=False,
        ),
    )
    parity = json.loads((bundle / "parity_point.json").read_text())
    for key in ["pmf_kcal_mol", "overlap"]:
        if not np.allclose(
            np.asarray(fit[key], float),
            np.asarray(parity[key], float),
            atol=1e-7,
            rtol=0,
            equal_nan=True,
        ):
            raise ValueError("Actual Violet/Azalea point parity failed: " + key)
    write(
        output / "cross_host_parity.json",
        dict(
            passed=True,
            tolerance=1e-7,
            keys=["pmf_kcal_mol", "overlap"],
            compact_manifest_sha256=digest(bundle / "manifest.json"),
        ),
    )
    point_hash = digest(output / "point.json")
    x = np.asarray(fit["centers"])
    y = np.array(fit["pmf_kcal_mol"], float)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 13,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    ax.plot(x, y, "o-", ms=3, lw=1.5, color="#205c89")
    ax.set(
        xlabel="Hard path progress, $s$",
        ylabel="Conditional PMF (kcal mol$^{-1}$)",
        title=f"Direct-seeded sampling: {horizon} ps per window",
    )
    ax.text(
        0.02,
        0.03,
        "63 windows • first5ps discarded once\nMixed proton channels • fresh uncertainty pending",
        transform=ax.transAxes,
        fontsize=10,
    )
    for suffix in ["png", "pdf"]:
        fig.savefig(output / f"direct_pmf.{suffix}", dpi=200)
    plt.close(fig)
    coordinate, counts = arguments[2], arguments[1]
    offsets = np.r_[0, np.cumsum(counts)]
    medians = np.array(
        [np.median(coordinate[offsets[i] : offsets[i + 1]]) for i in range(len(counts))]
    )
    order = np.argsort(medians, kind="stable")
    ordered = np.asarray(fit["overlap"])[np.ix_(order, order)]
    neighbors = [
        dict(
            left=cfg["windows"][int(order[i])]["label"],
            right=cfg["windows"][int(order[i + 1])]["label"],
            s_left=float(medians[order[i]]),
            s_right=float(medians[order[i + 1]]),
            overlap_forward=float(ordered[i, i + 1]),
            overlap_reverse=float(ordered[i + 1, i]),
        )
        for i in range(len(order) - 1)
    ]
    owners = []
    for window, selection in zip(cfg["windows"], summaries, strict=True):
        rows = [
            r
            for block in sorted(
                [b for b in blocks if b["window"] == window["label"]],
                key=lambda b: float(b["original_rows"][0]["time_ps"]),
            )
            for r in block["original_rows"]
        ]
        z = [int(rows[i]["hg1_owner"]) for i in selection["selected_indices"]]
        owners.append(
            dict(
                window=window["label"],
                counts={str(k): z.count(k) for k in sorted(set(z))},
                transitions=sum(a != b for a, b in zip(z[:-1], z[1:])),
            )
        )
    mask = (x >= 0) & (x <= 1) & np.isfinite(y)
    peak = np.flatnonzero(mask)[np.argmax(y[mask])]
    write(
        output / "diagnosis.json",
        dict(
            connected=fit["connected"],
            global_weight_ess=fit["global_weight_ess"],
            frames=int(sum(counts)),
            peak_s=float(x[peak]),
            peak_kcal_mol=float(y[peak]),
            peak_bin_weight_ess=fit["weight_ess_per_bin"][peak],
            peak_bin_frames=fit["frames_per_bin"][peak],
            ordered_windows=[cfg["windows"][int(i)]["label"] for i in order],
            neighbors=neighbors,
            weak_neighbors=[
                n
                for n in neighbors
                if min(n["overlap_forward"], n["overlap_reverse"]) < 0.01
            ],
            proton_owners=owners,
            interpretation="Connected overlap is necessary, not convergence; nearest-HG1 ownership is geometric, not a full reaction assignment.",
        ),
    )
    fig, ax = plt.subplots(figsize=(8, 7), layout="constrained")
    im = ax.imshow(ordered, origin="lower", cmap="magma", vmin=0, vmax=0.3)
    ax.set(
        xlabel="Windows ordered by median hard progress",
        ylabel="Windows ordered by median hard progress",
        title=f"Direct{horizon}ps: global MBAR overlap",
    )
    fig.colorbar(im, ax=ax, label="State overlap")
    fig.savefig(output / "direct_overlap.png", dpi=200)
    plt.close(fig)
    write(
        output / "state.json",
        dict(
            phase="point_and_overlap_complete_halves_active",
            point_sha256=point_hash,
            observed_utc=datetime.now(timezone.utc).isoformat(),
        ),
    )
    midpoint = (5 + horizon) / 2
    for name, lo, hi in [("early", 5, midpoint), ("late", midpoint, horizon)]:
        half, _, _ = fit_fixed_data(cfg, blocks, lo, hi)
        write(output / f"{name}_half.json", half)
    write(
        output / "state.json",
        dict(
            phase="conditional2005ps_refits_active",
            workers=2,
            replicates=200,
            point_sha256=point_hash,
            observed_utc=datetime.now(timezone.utc).isoformat(),
        ),
    )
    logging.info(
        "Point+overlap+halvescomplete;2005ps-blockrefits2CPU horizon%d", horizon
    )
    ci = contiguous_bootstrap(
        *arguments, chunk_frames=100, replicates=200, workers=2, seed=20261201
    )
    write(output / "ci200.json", ci)
    if ci["replicates"] != 200 or digest(output / "point.json") != point_hash:
        raise ValueError("Conditional uncertainty/point identity failed")
    # Pointwise support masking remains the unchanged qualified kernel behavior.
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    ax.plot(x, y, "o-", ms=3, color="#205c89")
    ax.fill_between(
        x,
        np.asarray(ci["lower_95_kcal_mol"], float),
        np.asarray(ci["upper_95_kcal_mol"], float),
        color="#205c89",
        alpha=0.2,
    )
    ax.set(
        xlabel="Hard path progress, $s$",
        ylabel="Conditional PMF (kcal mol$^{-1}$)",
        title=f"DIRECT {horizon}ps: conditional200-refit uncertainty",
    )
    ax.text(
        0.02,
        0.03,
        "Fixed5ps discard • mixed proton channels\nSampling unconverged; not a validated activation barrier",
        transform=ax.transAxes,
        fontsize=10,
    )
    fig.savefig(output / "direct_conditional_CI.png", dpi=200)
    plt.close(fig)
    names = [
        "cross_host_parity.json",
        "point.json",
        "ci200.json",
        "early_half.json",
        "late_half.json",
        "diagnosis.json",
        "source_manifest.json",
        "direct_pmf.png",
        "direct_pmf.pdf",
        "direct_overlap.png",
        "direct_conditional_CI.png",
    ]
    write(output / "publication_manifest.json", {n: digest(output / n) for n in names})
    write(
        output / "acceptance.json",
        dict(
            process_complete=True,
            native_export_manifest_sha256=digest(bundle / "manifest.json"),
            point_sha256=point_hash,
            CI_sha256=digest(output / "ci200.json"),
            horizon_ps=horizon,
            states=63,
            retained_frames=int(sum(counts)),
            replicates=200,
            chunk_frames=100,
            workers=2,
            seed=20261201,
            once_only_discard_ps=5,
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    write(
        output / "state.json",
        dict(
            phase="completed_hashverified",
            point_sha256=point_hash,
            CI_sha256=digest(output / "ci200.json"),
            observed_utc=datetime.now(timezone.utc).isoformat(),
            sampling_converged=False,
        ),
    )


def main() -> None:
    """Analyze one explicit immutable compact native checkpoint."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--horizon", type=int, required=True)
    args = parser.parse_args()
    analyze(args.bundle, args.output, args.horizon)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    main()
