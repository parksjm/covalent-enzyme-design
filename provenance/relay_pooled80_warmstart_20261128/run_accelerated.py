"""Fit frozen pooled uncertainty through the validated estimator API."""

from __future__ import annotations
import json
import logging
import time
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from nyl12_covalent.relay_pooled_estimator import paired_bootstrap, point
from nyl12_covalent.reaction_distance_stats import sha256

WORK = Path(__file__).resolve().parent / "results"
ANALYSIS = Path(
    "/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis"
)
SOURCE = (
    ANALYSIS
    / "main100_continuation_20261127/current_ext100/checkpoint_062_main80ps_supplement43"
)
BASELINE = ANALYSIS / "review_20261128_01/checkpoint_001_main70ps_supplement43"
LOGGER = logging.getLogger(__name__)


def save_json(name: str, data: object) -> None:
    """Write strict JSON into this analysis attempt only."""
    (WORK / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def render(result: dict, sources: dict, baseline: dict, intervals: dict | None) -> None:
    """Plot unsmoothed histograms and strictly conditional pointwise intervals."""
    edges = np.asarray(sources["config"]["s_bin_edges"])
    x = (edges[:-1] + edges[1:]) / 2
    pmf = np.asarray(result["projections"]["hard"]["pmf"], dtype=float)
    old = np.asarray(baseline["projections"]["hard"]["pmf"], dtype=float)
    plt.rcParams.update(
        {"font.size": 15, "axes.spines.right": False, "axes.spines.top": False}
    )
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(16, 7),
        gridspec_kw={"width_ratios": [1.8, 1]},
        constrained_layout=True,
    )
    for ax in axes:
        if intervals is not None:
            band = intervals["100"]["hard"]
            ax.fill_between(
                x,
                np.asarray(band["lower_95"], float),
                np.asarray(band["upper_95"], float),
                color="tab:red",
                alpha=0.18,
                label="Pooled 5 ps block: conditional pointwise 95%",
            )
            if "50" in intervals:
                short = intervals["50"]["hard"]
                ax.plot(
                    x,
                    np.asarray(short["lower_95"], float),
                    color="0.35",
                    ls=":",
                    lw=1,
                    label="2.5 ps block: conditional pointwise 95%",
                )
                ax.plot(
                    x, np.asarray(short["upper_95"], float), color="0.35", ls=":", lw=1
                )
        ax.plot(
            x,
            old,
            color="tab:blue",
            lw=2,
            label="Frozen main 70 ps + 43 checks (82,000 frames)",
        )
        ax.plot(
            x,
            pmf,
            color="tab:red",
            lw=2,
            label="Main 80 ps + 43 checks (97,100 frames)",
        )
        ax.set_xlabel("Projected path progress, s")
        ax.grid(alpha=0.18)
    axes[0].set(ylabel="Free energy relative to E–S (kcal mol⁻¹)", xlim=(-0.05, 1.10))
    axes[1].set(
        xlim=(0, 0.35), ylim=(-1, 13), title="Early region: weak statistical support"
    )
    for s, ess, share in ((0.2625, 1.71, 74.2), (0.2875, 2.72, 51.6)):
        idx = int(np.argmin(abs(x - s)))
        axes[1].annotate(
            f"s={s:.2f}: weight ESS {ess:.2f}\nlargest frame {share:.1f}%",
            (s, pmf[idx]),
            xytext=(0.025, 10 if s < 0.27 else 7.5),
            arrowprops={"arrowstyle": "-", "color": "0.3"},
            fontsize=11,
        )
    axes[0].legend(loc="upper left", fontsize=10)
    suffix = "point" if intervals is None else "conditional_ci"
    fig.suptitle(
        "Provisional relay acylation PMF at 300 K — frozen 100-history pool",
        fontsize=18,
    )
    fig.supxlabel(
        "Initial 5 ps discarded once per history. Correlation, initialization bias and unvisited states remain unresolved.",
        fontsize=11,
    )
    for ext in ("png", "pdf"):
        fig.savefig(WORK / f"pooled80_vs70_{suffix}.{ext}", dpi=190)
    plt.close(fig)


def main() -> None:
    """Verify frozen point parity, publish point plot, then run both block protocols."""
    WORK.mkdir(exist_ok=True)
    sources = json.loads((SOURCE / "sources.json").read_text())
    cached = np.load(SOURCE / "weights.npz")
    counts = cached["counts"]
    gate = bool(np.all(counts >= 200) and np.all(counts % 100 == 0))
    if not gate:
        raise ValueError("Actual counts fail two complete 5 ps blocks/history")
    data = dict(sources, q=cached["q"], counts=counts, bootstrap_eligible=gate)
    start = time.monotonic()
    result, projections, reduced, lw = point(data)
    frozen = json.loads((SOURCE / "point.json").read_text())
    np.testing.assert_allclose(lw, cached["logweights"], atol=1e-9, rtol=0)
    for key in result["projections"]:
        np.testing.assert_allclose(
            np.asarray(result["projections"][key]["pmf"], float),
            np.asarray(frozen["projections"][key]["pmf"], float),
            atol=1e-8,
            rtol=0,
            equal_nan=True,
        )
    save_json("point.json", result)
    baseline = json.loads((BASELINE / "point.json").read_text())
    render(result, sources, baseline, None)
    save_json(
        "acceptance.json",
        dict(
            exact_point_and_weight_parity=True,
            actual_count_gate=gate,
            minimum_retained_blocks_5ps=int(counts.min() // 100),
            source=str(SOURCE),
            sources_sha256=sha256(SOURCE / "sources.json"),
            weights_sha256=sha256(SOURCE / "weights.npz"),
            point_seconds=time.monotonic() - start,
            interval_scope="Conditional pointwise intervals; only two retained 5 ps grid blocks/history. Not ergodicity or sampling convergence proof.",
            sampling_converged=False,
        ),
    )
    LOGGER.info(
        "Point parity and plot complete in %.1f s; starting 200 x 5 ps refits",
        time.monotonic() - start,
    )
    intervals = {}
    for chunk in (100, 50):
        blockstart = time.monotonic()
        intervals[str(chunk)] = paired_bootstrap(
            reduced,
            counts,
            projections,
            chunk=chunk,
            replicates=200,
            workers=2,
            initial_f_k=np.asarray(result["f_k"]),
        )
        save_json(f"bootstrap_{chunk}frames.json", intervals[str(chunk)])
        render(result, sources, baseline, intervals)
        save_json(
            "progress.json",
            dict(
                completed_chunks_frames=list(intervals),
                latest_block_seconds=time.monotonic() - blockstart,
                total_seconds=time.monotonic() - start,
                process_complete=chunk == 50,
            ),
        )
        LOGGER.info("Finished chunk %d in %.1f s", chunk, time.monotonic() - blockstart)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
