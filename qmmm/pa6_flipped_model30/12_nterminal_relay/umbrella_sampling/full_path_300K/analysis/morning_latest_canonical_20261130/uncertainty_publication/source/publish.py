"""Publish matching existing canonical intervals after exact source equality gates."""

import argparse
from datetime import datetime
import hashlib
import json
import logging
from pathlib import Path
import time
from zoneinfo import ZoneInfo

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path: Path) -> dict:
    """Read one authoritative JSON record."""
    return json.loads(path.read_text())


def digest(path: Path) -> str:
    """Return the exact byte-level SHA256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, data: dict) -> None:
    """Write a fresh JSON publication record."""
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main(latest: Path, canonical: Path, output: Path) -> None:
    """Await existing canonical bootstrap, verify exact input equality and render."""
    started = time.monotonic()
    while not (canonical / "full15/acceptance.json").exists():
        if (canonical / "failure.json").exists():
            raise RuntimeError(
                f"Canonical follower failed: {canonical / 'failure.json'}"
            )
        if time.monotonic() - started > 24 * 3600:
            raise TimeoutError("Existing canonical200CI did not complete within24h")
        time.sleep(30)
    source = canonical / "full15"
    acceptance = read(source / "acceptance.json")
    if not acceptance["process_complete"] or not acceptance["conditional_200refit_CI"]:
        raise ValueError("Require accepted canonical200-refit checkpoint")
    manifest = read(latest / "canonical_sources.json")
    point = read(source / "point.json")
    if point["states"] != 174 or point["frames"] != 151200:
        raise ValueError("Canonical latest174/151200 source gate failed")
    if point["all_states"] != manifest["states"]:
        raise ValueError("Canonical history/bias/lineage metadata differs")
    with (
        np.load(source / "weights.npz") as fitted,
        np.load(latest / "pool.npz") as pool,
    ):
        for key in ("q", "counts"):
            if not np.array_equal(fitted[key], pool[key]):
                raise ValueError(f"Exact canonical {key} equality failed")
    intervals = read(source / "conditional_ci.json")
    date = datetime.now(ZoneInfo("America/New_York")).strftime("%d %B %Y")
    output.mkdir(parents=True, exist_ok=False)
    figure, axes = plt.subplots(2, 1, figsize=(12, 9), constrained_layout=True)
    summary = {}
    hard_edges = np.array(manifest["config"]["s_bin_edges"])
    for name, color, edges in (
        ("BGP", "#0072B2", np.linspace(0, 1, 41)),
        ("hard", "#666666", hard_edges),
    ):
        centers = (edges[:-1] + edges[1:]) / 2
        pmf = np.array(point["projections"][name]["pmf"], float)
        ci = intervals[name]
        draws = np.array(ci["replicates_pmf"], float)
        if draws.shape[0] != 200 or ci["disconnected_replicates"]:
            raise ValueError("Require200 connected canonical bootstrap refits")
        axes[0].plot(centers, pmf, color=color, label=name + " diagnostic")
        axes[0].fill_between(
            centers,
            np.array(ci["lower_95"], float),
            np.array(ci["upper_95"], float),
            color=color,
            alpha=0.2,
        )
        axes[1].semilogy(centers, point["projections"][name]["ESS"], color=color)
        supported = np.isfinite(pmf)
        if not np.isfinite(draws[:, supported]).all():
            raise ValueError(
                "Profile maximum interval requires full point support in every draw"
            )
        maximum_draws = draws[:, supported].max(axis=1)
        summary[name] = dict(
            profile_maximum_kcal_mol=float(np.nanmax(pmf)),
            profile_maximum_conditional_95_kcal_mol=np.percentile(
                maximum_draws, [2.5, 97.5]
            ).tolist(),
            physical_activation_barrier_claim=False,
        )
    axes[0].set_ylabel("Own-reference ΔF (kcal/mol)", fontsize=22)
    axes[1].set(xlim=(0, 1))
    axes[1].set_ylabel("Kish weight ESS", fontsize=22)
    axes[1].set_xlabel("Named progress coordinate s", fontsize=24)
    axes[0].legend(fontsize=17)
    for axis in axes:
        axis.tick_params(labelsize=18)
    figure.suptitle(
        f"{date} · latest canonical174 histories · 151200 frames\n"
        "200-refit conditional95% bands; physical basins and sampling convergence unresolved",
        fontsize=18,
    )
    for extension in ("png", "pdf"):
        figure.savefig(output / f"relay_full_path_conditional_CI.{extension}", dpi=180)
    plt.close(figure)
    write(
        output / "publication.json",
        dict(
            publication_date_new_york=date,
            states=174,
            frames=151200,
            source=str(source),
            exact_q_counts_states_equal=True,
            source_manifest_sha256=digest(latest / "canonical_sources.json"),
            conditional_ci_sha256=digest(source / "conditional_ci.json"),
            method="Existing200 globalMBAR refits; contiguous5ps blocks resampled separately within eachhistory; paired projections; pointwise conditional95%, not simultaneous or convergenceproof",
            profiles=summary,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )
    logging.info("Matching canonical intervals published at %s", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("latest", type=Path)
    parser.add_argument("canonical", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    main(args.latest, args.canonical, args.output)
