"""Publish a readable full-curve companion from exact qualified PMF arrays."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
CAMPAIGN = HERE.parents[2]


def read(name: str) -> dict:
    """Read one JSON artifact from the qualified frozen pool."""
    return json.loads((WORK / name).read_text())


def main() -> None:
    """Render exact point values and, when requested, their matching intervals."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-ci", action="store_true")
    args = parser.parse_args()
    assert read("job/status.json")["exit_status"] == 0
    acceptance = read("acceptance.json")
    assert acceptance["connected"] and acceptance["retained_frames"] == 139200
    assert acceptance["native_parity_validated"]
    request = read("analysis_request.json")
    inputs = [
        "point.json",
        "weights.npz",
        "dataset.npz",
        "sources.json",
        "acceptance.json",
        "analysis_request.json",
    ]
    for name, extension in (("dataset", "npz"), ("sources", "json")):
        assert (
            request[f"{name}_sha256"]
            == hashlib.sha256((WORK / f"{name}.{extension}").read_bytes()).hexdigest()
        )
    boot = None
    if args.require_ci:
        assert read("ci_job/status.json")["exit_status"] == 0
        accepted = read("uncertainty_acceptance.json")
        assert accepted["process_complete"] and accepted["replicates"] == 200
        assert accepted["block_ps"] == 5
        boot = read("bootstrap_100frames.json")
        inputs.extend(["bootstrap_100frames.json", "uncertainty_acceptance.json"])
        assert all(len(boot[name]["replicates_pmf"]) == 200 for name in ("hard", "BGP"))
    hashes = {
        name: hashlib.sha256((WORK / name).read_bytes()).hexdigest() for name in inputs
    }
    point = read("point.json")
    assert point["states"] == 122 and point["frames"] == 139200
    fig, ax = plt.subplots(figsize=(11, 7))
    plt.rcParams.update({"font.size": 12})
    all_x = []
    for name, color, label in (
        ("hard", "#c43d3d", "Hard nearest-segment"),
        ("BGP", "#1764b3", "Fixed smooth BGP"),
    ):
        p = point["projections"][name]
        edges = (
            np.array(request["config"]["s_bin_edges"])
            if name == "hard"
            else np.linspace(0, 1, 41)
        )
        x = (edges[:-1] + edges[1:]) / 2
        y = np.array(p["pmf"], float)
        all_x.extend(x[np.isfinite(y)].tolist())
        ax.plot(x, y, "o-", color=color, ms=4, lw=1.8, label=label)
        if boot is not None:
            ax.fill_between(
                x,
                np.array(boot[name]["lower_95"], float),
                np.array(boot[name]["upper_95"], float),
                color=color,
                alpha=0.18,
            )
    ax.set(
        xlabel="Normalized path progress, s",
        ylabel=r"Native-reference $\Delta F$ (kcal mol$^{-1}$)",
        xlim=(min(all_x) - 0.025, max(all_x) + 0.025),
        ylim=(-3, 31),
    )
    ax.tick_params(labelsize=12)
    ax.xaxis.label.set_size(14)
    ax.yaxis.label.set_size(14)
    ax.legend(loc="upper left", frameon=False, fontsize=13)
    ax.grid(alpha=0.16)
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Full relay PMF: hard and fixed smooth BGP", fontsize=18, y=0.97)
    fig.text(
        0.5,
        0.915,
        "122 histories · 139,200 retained frames · 300 K · accepted 29 Nov 2026, 14:24 EST pool",
        ha="center",
        fontsize=11,
    )
    line = (
        "Bands: matched 200-refit, 5 ps block, conditional pointwise 95% intervals."
        if boot is not None
        else "Point estimates only; matching 200-refit confidence intervals are computing."
    )
    fig.text(0.105, 0.065, line, fontsize=11)
    fig.text(
        0.105,
        0.03,
        "Distinct coordinate densities and reference cells at s = 0.0125; provisional profiles, not validated chemical barriers.",
        fontsize=10,
    )
    fig.subplots_adjust(left=0.105, right=0.98, bottom=0.18, top=0.86)
    kind = "conditional_ci" if boot is not None else "point_only"
    stem = f"relay_full_hard_vs_bgp_latest122_20261129_1424_readable_{kind}"
    for ext in ("png", "pdf"):
        destination = CAMPAIGN / "plots" / f"{stem}.{ext}"
        if destination.exists():
            raise FileExistsError(destination)
        fig.savefig(destination, dpi=220)
    assert hashes == {
        name: hashlib.sha256((WORK / name).read_bytes()).hexdigest() for name in inputs
    }
    (HERE / f"readable_acceptance_{kind}.json").write_text(
        json.dumps(
            dict(
                states=122,
                frames=139200,
                source_sha256=hashes,
                matched_ci=boot is not None,
                process_complete=True,
                no_refit=True,
            ),
            indent=2,
        )
        + "\n"
    )
    plt.close(fig)
    logging.info("Published readable full profile: %s", kind)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
