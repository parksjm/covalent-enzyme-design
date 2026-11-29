"""Display existing paired refit intervals in their exact native density references."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = {"hard": "#b44b32", "BGP": "#236d9f"}


def main() -> None:
    """Render unchanged native-reference bands and additive-invariant contrasts."""
    results = json.loads((HERE / "results.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.2), layout="constrained")
    for column, (region, feature) in enumerate(
        [((0, 0.3), "early"), ((0.48, 0.615), "mid")]
    ):
        ax = axes[0, column]
        for name in ("hard", "BGP"):
            p = results["profiles"][name]
            x = np.array(p["centers"])
            ax.plot(x, p["pmf"], "o-", color=COLORS[name], ms=4, label=name)
            ax.fill_between(
                x,
                np.array(p["lower_95"], float),
                np.array(p["upper_95"], float),
                color=COLORS[name],
                alpha=0.17,
            )
        ax.set(
            xlim=region,
            ylim=((-1, 6) if column == 0 else (21, 25)),
            xlabel="Normalized path coordinate s",
            ylabel="Native-reference PMF (kcal/mol)",
            title=(
                "A  Early broad hump survives the coordinate change"
                if column == 0
                else "B  Local hard-only maximum near the 155° turn"
            ),
        )
        ax.legend(frameon=False)
        ax = axes[1, column]
        for i, name in enumerate(("hard", "BGP")):
            item = results["fixed_feature_contrasts"][name][feature]
            point = item["contrast_kcal_mol"]
            ax.errorbar(
                i,
                point,
                yerr=np.array([[point - item["lower_95"]], [item["upper_95"] - point]]),
                fmt="o",
                color=COLORS[name],
                capsize=5,
                ms=7,
            )
            ax.text(
                i + 0.05,
                point,
                f"{point:.3f}\n[{item['lower_95']:.3f}, {item['upper_95']:.3f}]",
                va="center",
                fontsize=9,
            )
        ax.axhline(0, lw=1, color=".6", ls=":")
        ax.set(
            xticks=[0, 1],
            xticklabels=["hard", "fixed BGP"],
            xlim=(-0.35, 1.7),
            ylabel="Fixed local contrast (kcal/mol)",
            title=(
                "C  F(.1125) minus interpolation of .0375 and .1625"
                if column == 0
                else "D  F(.5375) minus interpolation of .5125 and .5875"
            ),
        )
    fig.suptitle(
        "Existing 200 paired MBAR refits · no additional bootstrap or sampling\nWithin-history contiguous 5 ps blocks; conditional uncertainty only",
        fontsize=14,
    )
    fig.supxlabel(
        "A–B retain the original distinct density-reference cells; their additive heights cannot be directly compared.\nC–D contrasts cancel each draw's additive zero. Intervals do not certify sampling convergence or physical metastability.",
        fontsize=9,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"native_reference_uncertainty.{suffix}", dpi=220)


if __name__ == "__main__":
    main()
