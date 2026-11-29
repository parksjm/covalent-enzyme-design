"""Render readable labelled BGP PMF and support from the exact accepted146 fit."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def digest(path: Path) -> str:
    """Return an existing artifact's SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Plot unchanged accepted arrays with explicit units, reference and limits."""
    here = Path(__file__).resolve().parent
    work = here.parent
    inputs = [
        work / name
        for name in (
            "point.json",
            "weights.npz",
            "sources.json",
            "analysis_request.json",
            "acceptance.json",
        )
    ]
    inputs.append(Path(__file__).resolve())
    before = {str(p): digest(p) for p in inputs}
    accepted = json.loads((work / "acceptance.json").read_text())
    if not (
        accepted["native_parity_validated"]
        and accepted["connected"]
        and accepted["independent_histories"] == 146
        and accepted["retained_frames"] == 143200
    ):
        raise ValueError("Wrong or unaccepted frozen pool")
    point = json.loads((work / "point.json").read_text())
    request = json.loads((work / "analysis_request.json").read_text())
    for name, extension in (("dataset", "npz"), ("sources", "json")):
        if digest(work / f"{name}.{extension}") != request[f"{name}_sha256"]:
            raise ValueError("Exact frozen dataset identity changed")
    projection = point["projections"]["BGP"]
    x = (np.arange(40) + 0.5) / 40
    pmf = np.array(projection["pmf"], float)
    ess = np.array(projection["ESS"], float)
    if pmf[0] != 0 or not np.isfinite(pmf).all():
        raise ValueError("Fixed first BGP reference cell/support changed")
    low = ess < 10
    peak = int(np.argmax(pmf))
    plt.rcParams.update({"font.size": 13, "axes.labelsize": 14})
    fig, axes = plt.subplots(
        2, 1, figsize=(11.6, 9.3), sharex=True, gridspec_kw={"height_ratios": [3.4, 1]}
    )
    axes[0].plot(x, pmf, "o-", color="#1764b3", ms=4, lw=1.8)
    axes[0].plot(x[low], pmf[low], "D", mfc="white", mec="#1764b3", ms=7)
    axes[0].set_ylabel(r"PMF (kcal mol$^{-1}$)")
    axes[0].set_ylim(-4, 31)
    axes[0].text(
        0.025,
        0.96,
        "Point estimate; CI not yet eligible\nSampling convergence unresolved",
        transform=axes[0].transAxes,
        va="top",
        fontsize=13,
    )
    axes[0].annotate(
        f"{pmf[peak]:.2f} kcal mol⁻¹ at s = {x[peak]:.4f}",
        xy=(x[peak], pmf[peak]),
        xytext=(0.41, 28.8),
        arrowprops={"arrowstyle": "-", "color": "0.4"},
        fontsize=12,
    )
    axes[1].semilogy(x, ess, "o-", color="#1764b3", ms=4, lw=1.3)
    axes[1].axhline(10, color="0.45", ls=":", lw=1)
    axes[1].set_ylabel("Weight ESS")
    axes[1].set_xlabel("Fixed BGP path progress, s")
    axes[1].set_xlim(0, 1)
    for ax in axes:
        ax.grid(alpha=0.18)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(
        "Latest accepted relay PMF\n146 histories · 143,200 retained frames · 300 K",
        fontsize=18,
        y=0.975,
    )
    fig.text(
        0.5,
        0.895,
        "Original 57: 100 ps · Older 65: 30 ps · New 24 controls: 10 ps",
        ha="center",
        fontsize=12,
    )
    paragraphs = [
        "Reference: PMF = 0 in the first fixed BGP cell (s = 0.0125). BGP uses the unchanged native path and fixed mapping; coordinate density affects profile heights and compresses endpoint fluctuations.",
        "Initial 5 ps production discarded once per history. Each new control retains one 5 ps block; the fixed confidence-interval procedure requires at least two. No older uncertainty band is shown.",
        "Open diamonds: weight ESS < 10. Weight ESS is not an independent sample count. The 28 new three-CV histories remain ineligible. This profile maximum is not a validated activation free energy.",
    ]
    caption = "\n".join(textwrap.fill(text, width=112) for text in paragraphs)
    text = fig.text(0.075, 0.025, caption, fontsize=10.5, va="bottom", linespacing=1.45)
    fig.subplots_adjust(left=0.10, right=0.975, top=0.855, bottom=0.265, hspace=0.13)
    fig.canvas.draw()
    bounds = text.get_window_extent(fig.canvas.get_renderer())
    if (
        bounds.x0 < 0
        or bounds.x1 > fig.bbox.width
        or bounds.y0 < 0
        or bounds.y1 > fig.bbox.height
    ):
        raise ValueError("Caption extends outside figure canvas")
    stem = "relay_bgp_latest146_143200_point_only_readable"
    for extension in ("png", "pdf"):
        target = here / f"{stem}.{extension}"
        if target.exists():
            raise FileExistsError(target)
        fig.savefig(target, dpi=220, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    after = {str(p): digest(p) for p in inputs}
    if before != after:
        raise ValueError("Accepted fit or source changed during rendering")
    result = dict(
        process_complete=True,
        plot_only=True,
        no_refit=True,
        source_sha256=before,
        histories=146,
        retained_frames=143200,
        maximum_kcal_mol=float(pmf[peak]),
        maximum_s=float(x[peak]),
        reference_s=0.0125,
        ci_current=False,
        sampling_converged=False,
        caption_inside_canvas=True,
        artifacts={p.name: digest(p) for p in here.glob(stem + ".*")},
    )
    (here / "acceptance.json").write_text(json.dumps(result, indent=2) + "\n")
    logging.info(
        "Published readable current146 BGP point from unchanged accepted arrays"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
