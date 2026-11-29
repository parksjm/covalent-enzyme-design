"""Static scientific evidence for start-dependent relay-US orthogonal motion."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WORK = Path(__file__).resolve().parent
FROZEN = WORK.parent.parent / "refresh_20261129"
COLORS = ("#444444", "#0072B2", "#D55E00")


def save(fig: plt.Figure, stem: str) -> None:
    """Preserve a readable raster and vector version of one evidence figure."""
    fig.tight_layout()
    for suffix in ("png", "pdf"):
        fig.savefig(WORK / f"{stem}.{suffix}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Plot chronological histories, exact-bias marginals and block diagnostics."""
    sources = json.loads((FROZEN / "sources.json").read_text())
    z = np.load(FROZEN / "weights.npz")
    offsets = np.r_[0, np.cumsum(z["counts"])]
    rows = json.loads((WORK / "windows.json").read_text())
    lookup = {state["state_id"]: j for j, state in enumerate(sources["states"])}
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True, sharey=True)
    fig_hist, ax_hist = plt.subplots(1, 2, figsize=(10, 4), sharex=True, sharey=True)
    for row, number in enumerate((26, 28)):
        ids = [
            f"main57/activation_full_{number:03d}",
            f"geranium_mixing6/A{number:03d}_original",
            f"geranium_mixing6/A{number:03d}_late",
        ]
        for state_id, color, label in zip(
            ids,
            COLORS,
            ("main 100 ps", "independent original start", "independent late start"),
            strict=True,
        ):
            j = lookup[state_id]
            y = z["q"][offsets[j] : offsets[j + 1], 2]
            t = 5.05 + np.arange(len(y)) * 0.05
            axes[row].plot(t, y, color=color, alpha=0.7, lw=0.6, label=label)
            # Equal final 25 ps avoids confusing unequal duration with a state shift.
            ax_hist[row].hist(
                y[-500:],
                bins=np.arange(-3.5, -0.45, 0.1),
                density=True,
                histtype="step",
                lw=1.4,
                color=color,
                label=label,
            )
        axes[row].set_title(
            f"A{number:03d}: identical q_acyl/q_act bias; q_del unrestrained"
        )
        axes[row].set_ylabel("q_del (Å)")
        ax_hist[row].set_title(f"A{number:03d}: last 25 retained ps per history")
        ax_hist[row].set_xlabel("q_del (Å)")
    axes[-1].set_xlabel("Production time (ps); first 5 ps discarded once")
    axes[0].legend(fontsize=8, ncol=3, loc="lower right")
    fig.suptitle("Persistent orthogonal basin dependence at the same umbrella bias")
    ax_hist[0].set_ylabel("Biased probability density (Å⁻¹)")
    ax_hist[-1].legend(fontsize=8)
    fig_hist.suptitle("Start dependence remains after matching trajectory duration")
    save(fig, "same_bias_chronology")
    save(fig_hist, "same_bias_histograms")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for state_id, color in zip(
        [
            "main57/activation_full_026",
            "main57/activation_full_028",
            "main57/activation_full_031",
        ],
        COLORS,
        strict=True,
    ):
        record = next(x for x in rows if x["state_id"] == state_id)
        o = record["observables"]["q_del_A"]
        times = [2.5, 5, 10, 20]
        values = [o[f"block_{ps:g}ps_variance_inflation"] for ps in times]
        axes[0].plot(
            times, values, marker="o", color=color, label=state_id.split("/")[-1]
        )
        j = lookup[state_id]
        x = z["q"][offsets[j] : offsets[j + 1], 2]
        x = x - x.mean()
        ac = np.correlate(x, x, "full")[len(x) - 1 :]
        ac /= np.arange(len(x), 0, -1)
        ac /= ac[0]
        axes[1].plot(np.arange(401) * 0.05, ac[:401], color=color)
    axes[0].set_xlabel("Contiguous block length (ps)")
    axes[0].set_ylabel("Observed block-mean variance / IID prediction")
    axes[0].legend(fontsize=8)
    axes[1].set_xlabel("Lag (ps)")
    axes[1].set_ylabel("q_del autocorrelation")
    axes[1].axvline(5, color="k", ls="--", lw=0.7)
    fig.suptitle("Five-ps blocks miss long orthogonal correlations in A026/A028")
    save(fig, "block_length_diagnostic")


if __name__ == "__main__":
    main()
