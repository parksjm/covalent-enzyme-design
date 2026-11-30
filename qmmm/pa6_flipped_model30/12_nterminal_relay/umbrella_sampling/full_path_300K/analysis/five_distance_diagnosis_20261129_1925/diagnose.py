"""Diagnose native weighted distances against fixed reference and chronological time."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "pyproject.toml").is_file())
FROZEN = HERE.parent / "latest_refresh_20261129_1800"
sys.path.insert(0, str(FROZEN / "source"))
sys.path.insert(0, str(FROZEN / "reactive_support"))
from nyl12_covalent.relay_umbrella_path import path_candidates  # noqa: E402
from source.projection_fixed import smooth_progress, uniform_nodes  # noqa: E402

KEYS = ("r_og1_hg1", "r_nleave_hg1", "r_nalpha_hg1", "r_c_og1", "r_c_n")
REFKEYS = ("HG_OG", "HG_NL", "HG_N", "C_OG", "C_NL")
LABELS = (
    "Thr233 OG1–HG1",
    "HG1–substrate amide N",
    "Thr233 Nα–HG1",
    "Thr233 OG1–acyl C",
    "Acyl C–substrate amide N",
)
COLORS = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
plt.rcParams.update(
    {
        "font.size": 16,
        "axes.labelsize": 18,
        "axes.titlesize": 18,
        "legend.fontsize": 13,
        "pdf.fonttype": 42,
    }
)


def sha(path: Path) -> str:
    """Return exact source digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quantile(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Return weighted 10/50/90 percentiles of observed values."""
    order = np.argsort(x)
    return np.interp((0.1, 0.5, 0.9), np.cumsum(w[order]) / w.sum(), x[order])


def save(fig: plt.Figure, name: str) -> None:
    """Save matching print/vector figures."""
    fig.savefig(HERE / f"{name}.png", dpi=220, bbox_inches="tight")
    fig.savefig(HERE / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Verify identities and render weighted distributions without refitting."""
    cache = FROZEN / "reactive_support/frames.npz"
    sources_file = FROZEN / "sources.json"
    a = np.load(cache)
    meta = json.loads(sources_file.read_text())
    path = np.array(meta["config"]["path_3cv_A"])
    nodes, _ = uniform_nodes(path, 153)
    for j, (left, right) in enumerate(
        (
            ("r_c_n", "r_c_og1"),
            ("r_og1_hg1", "r_nalpha_hg1"),
            ("r_nalpha_hg1", "r_nleave_hg1"),
        )
    ):
        np.testing.assert_allclose(a[left] - a[right], a["q"][:, j], atol=1e-6)
    base = HERE.parents[3]
    reverse = path_candidates(base, "01_activation_reverse")
    forward = path_candidates(base, "02_acylation_forward")
    route = [reverse[-1], *reversed(reverse[1:-1]), reverse[0], *forward[1:]]
    reference_q = np.array(
        [[r["features"][k] for k in ("q_acyl", "q_act", "q_del")] for r in route]
    )
    np.testing.assert_allclose(reference_q, path, atol=1e-12)
    ref = []
    hashes = {str(p): sha(p) for p in (cache, sources_file, Path(__file__))}
    for r in route:
        receipt = json.loads(r["evidence"].read_text())
        geom = (
            receipt["initial_geometry"]
            if "initial_geometry" in receipt
            else receipt["geometry"]
        )
        ref.append([geom["distances_A"][k] for k in REFKEYS])
        hashes[str(r["evidence"])] = sha(r["evidence"])
    ref = np.array(ref)
    ref_s = smooth_progress(reference_q, nodes, 56.36835607868901)[0]
    ref_rows = [
        {
            "reference_index": i,
            "s": float(s),
            "seed_id": r["seed_id"],
            "evidence": str(r["evidence"]),
            **dict(zip(KEYS, d.tolist())),
        }
        for i, (r, s, d) in enumerate(zip(route, ref_s, ref, strict=True))
    ]
    (HERE / "reference.json").write_text(json.dumps(ref_rows, indent=2) + "\n")
    w, s, hist = a["weights"], a["s"], a["history"]
    edges = np.linspace(0, 1, 41)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        m = (s >= lo) & (s < hi)
        if not m.any():
            continue
        ww = w[m]
        hw = np.bincount(hist[m], weights=ww, minlength=len(meta["states"]))
        top = np.argsort(hw)[-3:][::-1]
        row = {
            "lower": float(lo),
            "upper": float(hi),
            "s": float((lo + hi) / 2),
            "count": int(m.sum()),
            "mass": float(ww.sum()),
            "weight_ess": float(ww.sum() ** 2 / (ww @ ww)),
            "top_histories": [
                {
                    "index": int(h),
                    "id": meta["states"][h]["state_id"],
                    "fraction": float(hw[h] / ww.sum()),
                }
                for h in top
            ],
            "q_mean": np.average(a["q"][m], axis=0, weights=ww).tolist(),
        }
        for k in KEYS:
            row[k] = {
                "mean": float(np.average(a[k][m], weights=ww)),
                "p10_median_p90": quantile(a[k][m], ww).tolist(),
            }
        rows.append(row)
    (HERE / "weighted_bins.json").write_text(json.dumps(rows, indent=2) + "\n")
    with (HERE / "weighted_bins.csv").open("w") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=(
                "lower",
                "upper",
                "count",
                "weight_ess",
                *[
                    f"{k}_{stat}"
                    for k in KEYS
                    for stat in ("mean", "p10", "median", "p90")
                ],
            ),
        )
        writer.writeheader()
        for row in rows:
            out = {k: row[k] for k in ("lower", "upper", "count", "weight_ess")}
            for k in KEYS:
                out[f"{k}_mean"] = row[k]["mean"]
                out.update(
                    dict(
                        zip(
                            [f"{k}_{v}" for v in ("p10", "median", "p90")],
                            row[k]["p10_median_p90"],
                        )
                    )
                )
            writer.writerow(out)
    fig, axs = plt.subplots(1, 2, figsize=(17, 6.5), constrained_layout=True)
    xx = np.array([r["s"] for r in rows])
    for k, label, color, rr in zip(KEYS, LABELS, COLORS, ref.T, strict=True):
        stats = np.array([r[k]["p10_median_p90"] for r in rows])
        axs[0].plot(xx, [r[k]["mean"] for r in rows], color=color, lw=2.6, label=label)
        axs[0].fill_between(xx, stats[:, 0], stats[:, 2], color=color, alpha=0.13)
        axs[1].plot(ref_s, rr, ".-", color=color, lw=2, ms=5, label=label)
    for ax in axs:
        ax.set(
            xlabel="True BGP progress, s",
            ylabel="Distance (Å)",
            xlim=(0, 1),
            ylim=(0.7, 5.7),
        )
        ax.grid(alpha=0.2)
    axs[0].set_title("A  Native umbrella ensemble: weighted means")
    axs[1].set_title("B  Fixed 39-image structural reference")
    axs[0].legend(loc="upper right")
    axs[0].text(
        0.98,
        0.63,
        "Sampling not converged",
        ha="right",
        transform=axs[0].transAxes,
        fontsize=14,
    )
    axs[1].text(
        0.98,
        0.94,
        "Driven/relaxed reference; not a time trajectory",
        ha="right",
        transform=axs[1].transAxes,
        fontsize=13,
    )
    fig.text(
        0.03,
        -0.035,
        "Shading: weighted 10–90% observed spread, not a confidence interval. 146 histories; 143,200 observations; initial 5 ps discarded once/history.",
        fontsize=13,
    )
    save(fig, "five_reactive_distances")
    fig, axs = plt.subplots(3, 2, figsize=(15, 14), constrained_layout=True)
    early = s < 0.325
    xe, ye = np.linspace(1.2, 5.0, 48), np.linspace(-1.5, 1.8, 43)
    for col, mask in enumerate((np.ones(len(w), dtype=bool), early)):
        H = np.histogram2d(
            a["r_c_og1"][mask], a["q"][mask, 1], bins=(xe, ye), weights=w[mask]
        )[0]
        H2 = np.histogram2d(
            a["r_c_og1"][mask], a["q"][mask, 1], bins=(xe, ye), weights=w[mask] ** 2
        )[0]
        N = np.histogram2d(a["r_c_og1"][mask], a["q"][mask, 1], bins=(xe, ye))[0]
        F = np.full(H.shape, np.nan)
        F[H > 0] = -0.5961612776 * np.log(H[H > 0] / H.max())
        E = np.divide(H * H, H2, out=np.zeros_like(H), where=H2 > 0)
        for ax, value, title in zip(
            axs[:, col],
            (F, N, E),
            ("Relative F (kcal mol⁻¹)", "Raw observations", "Weight ESS"),
            strict=True,
        ):
            im = ax.pcolormesh(
                xe,
                ye,
                np.ma.masked_where(N == 0, value).T,
                shading="flat",
                cmap="viridis_r" if title.startswith("Weighted") else "viridis",
            )
            fig.colorbar(im, ax=ax, shrink=0.85)
            ax.plot(ref[:, 3], reference_q[:, 1], "r.-", lw=1.4, ms=4)
            ax.set(
                xlabel="Thr233 OG1–acyl C (Å)",
                ylabel=r"$q_{\mathrm{act}}$ (Å)",
                title=("Full ensemble: " if col == 0 else "Early s < 0.325: ") + title,
            )
    fig.suptitle(
        "Physical-coordinate support at 300 K · sampling not converged", fontsize=20
    )
    fig.text(
        0.15,
        -0.025,
        "Red: fixed structural reference. q_act = r(OG1,HG1) − r(Nα,HG1). Empty cells have no observations.",
        fontsize=13,
    )
    save(fig, "physical_coordinate_support")
    selected = []
    for row in rows:
        if row["lower"] < 0.325:
            for h in row["top_histories"]:
                if h["index"] not in selected:
                    selected.append(h["index"])
    selected = [0, 2, 101, 107, 115, 93]
    fig, axs = plt.subplots(
        len(selected), 2, figsize=(16, 2.7 * len(selected)), constrained_layout=True
    )
    traces = []
    for h, axrow in zip(selected, axs, strict=True):
        m = hist == h
        tt = a["time_ps"][m]
        co = a["r_c_og1"][m]
        for ax, value, label in zip(
            axrow, (co, s[m]), ("OG1–acyl C (Å)", "True BGP s"), strict=True
        ):
            ax.plot(tt, value, lw=0.7)
            ax.set(xlabel="Native production time (ps)", ylabel=label)
            ax.grid(alpha=0.2)
        axrow[0].set_title(meta["states"][h]["state_id"], fontsize=13)
        traces.append(
            {
                "index": h,
                "state_id": meta["states"][h]["state_id"],
                "early_weight_fraction": float(w[m & early].sum() / w[early].sum()),
                "r_c_og1_range": [float(co.min()), float(co.max())],
                "s_range": [float(s[m].min()), float(s[m].max())],
                "early_late_r_c_og1_means": [
                    float(np.mean(co[: len(co) // 2])),
                    float(np.mean(co[len(co) // 2 :])),
                ],
            }
        )
    save(fig, "native_chronological_controls")
    summary = {
        "histories": len(meta["states"]),
        "observations": len(w),
        "coordinate_identity_verified": True,
        "reference_exact_q_parity": True,
        "weights_refitted": False,
        "discard": "Once-only initial 5 ps, inherited accepted cache",
        "reference_q_acyl_negative_steps": np.flatnonzero(
            np.diff(reference_q[:, 0]) < 0
        ).tolist(),
        "reference_co_increasing_steps": np.flatnonzero(
            np.diff(ref[:, 3]) > 0
        ).tolist(),
        "selected_chronological_controls": traces,
        "scope": "Conditional distributions, not a kinetic trajectory or convergence certification",
        "input_sha256": hashes,
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    logging.info(
        "Saved five-distance/reference, physical support and native chronology diagnostics"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    main()
