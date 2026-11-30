"""Explicit-dataset rendering adapted from the retained qualified pooled renderer."""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot_full_path(report: dict, definitions: dict, output: Path) -> None:
    """Render the complete relay marginal with native bins and explicit support.

    Args:
        report: Actual pooled fit including explicit history/prefix metadata.
        definitions: Frozen source-bound projection definitions.
        output: New artifact directory.
    """
    figure, axes = plt.subplots(
        2, 1, figsize=(12, 8), sharex=True, constrained_layout=True
    )
    for name, color in (("BGP", "#0072B2"), ("hard", "#777777")):
        p = definitions[name]
        h = report["projections"][name]
        centers = (p["edges"][:-1] + p["edges"][1:]) / 2
        axes[0].plot(
            centers,
            np.asarray(h["pmf"], float),
            label=name + " diagnostic",
            color=color,
        )
        axes[1].semilogy(centers, h["ESS"], label=name, color=color)
    axes[0].set_ylabel("Own-reference ΔF (kcal/mol)", fontsize=22)
    axes[1].set_ylabel("Kish weight ESS", fontsize=22)
    axes[1].set_xlabel("Progress coordinate s", fontsize=24)
    axes[1].set_xlim(0, 1)
    for axis in axes:
        axis.tick_params(labelsize=18)
        axis.legend(fontsize=16)
    figure.suptitle(
        f"Full relay marginal · {report['states']} histories · new prefixes {report['supplemental_horizon_ps']} ps\nPoint only; BGP diagnostic; physical basins and sampling convergence unresolved",
        fontsize=19,
    )
    figure.savefig(output / "relay_full_path.png", dpi=180, bbox_inches="tight")
    figure.savefig(output / "relay_full_path.pdf", bbox_inches="tight")
    plt.close(figure)


def plot_report(
    report: dict, definitions: dict, output: Path, intervals: dict | None = None
) -> None:
    """Write legible hard/BGP/physical/2D diagnostics without altering primary plots."""
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    for name, color in [("hard", "black"), ("BGP", "tab:blue")]:
        p = definitions[name]
        h = report["projections"][name]
        centers = (p["edges"][:-1] + p["edges"][1:]) / 2
        axes[0, 0].plot(centers, h["pmf"], label=name, color=color)
        if intervals is not None:
            ci = intervals[name]
            axes[0, 0].fill_between(
                centers,
                np.asarray(ci["lower_95"], float),
                np.asarray(ci["upper_95"], float),
                alpha=0.18,
                color=color,
            )
    axes[0, 0].set(
        xlabel="Named progress coordinate (different measures)",
        ylabel="Own-reference ΔF [kcal/mol]",
        title="Full-path marginal diagnostics; BGP interpretation unresolved",
    )
    axes[0, 0].legend()
    name = "initial_q_act"
    p = definitions[name]
    h = report["projections"][name]
    centers = (p["edges"][:-1] + p["edges"][1:]) / 2
    axes[0, 1].plot(centers, h["pmf"])
    if intervals is not None:
        axes[0, 1].fill_between(
            centers,
            np.asarray(intervals[name]["lower_95"], float),
            np.asarray(intervals[name]["upper_95"], float),
            alpha=0.2,
        )
    axes[0, 1].set(
        xlim=(-1.4, 1.4),
        xlabel="Physical q_act [Å]",
        ylabel="Conditional ΔF [kcal/mol]",
        title="Initial branch −2≤q_acyl<−0.8Å",
    )
    p = definitions["initial_2D"]
    f = np.array(report["projections"]["initial_2D"]["pmf"], float).reshape(p["shape"])
    mesh = axes[1, 0].pcolormesh(
        p["x_edges"],
        p["y_edges"],
        f.T,
        vmin=-2,
        vmax=20,
        shading="flat",
        cmap="viridis",
    )
    axes[1, 0].set(
        xlim=(-1.4, 1.4),
        xlabel="q_act [Å]",
        ylabel="q_acyl [Å]",
        title="Initial-branch 2D; same global weights",
    )
    fig.colorbar(mesh, ax=axes[1, 0], label="Reference-cell ΔF [kcal/mol]")
    hard = definitions["hard"]
    centers = (hard["edges"][:-1] + hard["edges"][1:]) / 2
    axes[1, 1].semilogy(
        centers, report["projections"]["hard"]["ESS"], label="Weight ESS"
    )
    axes[1, 1].set(
        xlabel="Hard progress s",
        ylabel="Kish weight ESS (not temporal ESS)",
        title="Support, including product tail",
    )
    subtitle = (
        "POINT ONLY; CIs UNRESOLVED/pending; see strict source chunk gate"
        if intervals is None
        else "Pointwise conditional95%; same200lineage-block resamples for all panels"
    )
    fig.suptitle(
        f"{report['states']} MBAR histories · explicit frozen dataset · new prefixes {report['supplemental_horizon_ps']} ps\n{subtitle}"
    )
    fig.savefig(
        output
        / ("pooled_point.png" if intervals is None else "pooled_conditional_CI.png"),
        dpi=170,
    )
    plt.close(fig)
