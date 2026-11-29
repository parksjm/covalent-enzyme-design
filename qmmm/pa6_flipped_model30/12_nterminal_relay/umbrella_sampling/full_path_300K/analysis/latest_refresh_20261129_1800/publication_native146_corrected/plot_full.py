"""Publish complete frozen profiles with unchanged native-reference intervals."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from nyl12_covalent.relay_pooled_estimator import make_projections

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
FROZEN = HERE.parent
COLORS = {"hard": "#c43d3d", "BGP": "#1764b3"}
KT = 0.00198720425864083 * 300
LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return the SHA-256 digest of an existing artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: object) -> None:
    """Write strict, human-readable JSON without nonfinite values."""
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def main() -> None:
    """Verify the frozen arrays and publish full profiles without refitting."""
    sources = [
        FROZEN / "point.json",
        FROZEN / "weights.npz",
        FROZEN / "analysis_request.json",
        FROZEN / "sources.json",
        Path(__file__).resolve(),
    ]
    has_ci = (FROZEN / "uncertainty_acceptance.json").exists()
    if has_ci:
        sources.extend(
            [
                FROZEN / "bootstrap_100frames.json",
                FROZEN / "uncertainty_acceptance.json",
            ]
        )
    (CAMPAIGN / "plots").mkdir(exist_ok=True)
    before = {str(p): digest(p) for p in sources}
    point = json.loads(sources[0].read_text())
    boot = (
        json.loads((FROZEN / "bootstrap_100frames.json").read_text())
        if has_ci
        else None
    )
    cached = np.load(FROZEN / "weights.npz")
    config = json.loads((FROZEN / "analysis_request.json").read_text())["config"]
    assert point["states"] == 146 and point["frames"] == 143200
    if has_ci:
        assert (
            json.loads((FROZEN / "uncertainty_acceptance.json").read_text())[
                "replicates"
            ]
            == 200
        )
    publication_kind = "conditional_ci" if has_ci else "point_only"
    definitions = make_projections(cached["q"], config)
    frames = {name: value["values"] for name, value in definitions.items()}
    frames["weights"] = np.exp(cached["logweights"])
    results = dict(states=146, frames=143200, temperature_K=300, profiles={})
    for name in ("hard", "BGP"):
        p = point["projections"][name]
        edges = definitions[name]["edges"]
        results["profiles"][name] = dict(
            centers=((edges[:-1] + edges[1:]) / 2).tolist(),
            pmf=p["pmf"],
            mass=p["mass"],
            counts=p["counts"],
            ess=p["ESS"],
            lower_95=boot[name]["lower_95"] if has_ci else [None] * len(p["pmf"]),
            upper_95=boot[name]["upper_95"] if has_ci else [None] * len(p["pmf"]),
        )
    w = np.exp(cached["logweights"] - np.max(cached["logweights"]))
    w /= w.sum()
    np.testing.assert_allclose(w, frames["weights"], rtol=1e-12, atol=1e-16)
    checks, rows = {}, []
    for name, profile in results["profiles"].items():
        edges = (
            np.array(config["s_bin_edges"]) if name == "hard" else np.linspace(0, 1, 41)
        )
        counts = np.histogram(frames[name], edges)[0]
        indices = np.searchsorted(edges, frames[name], side="right") - 1
        assert np.all((indices >= 0) & (indices < len(counts)))
        mass = np.bincount(indices, weights=w, minlength=len(counts))
        squared = np.bincount(indices, weights=w * w, minlength=len(counts))
        occupied = counts > 0
        ess = np.full_like(mass, np.nan)
        ess[occupied] = mass[occupied] ** 2 / squared[occupied]
        expected = point["projections"][name]
        np.testing.assert_array_equal(counts, profile["counts"])
        np.testing.assert_array_equal(counts, expected["counts"])
        np.testing.assert_allclose(mass, profile["mass"], rtol=1e-5, atol=1e-14)
        np.testing.assert_allclose(
            ess, np.array(profile["ess"], float), rtol=1e-10, atol=1e-8, equal_nan=True
        )
        for key in ("pmf", "lower_95", "upper_95"):
            reference = (
                expected[key]
                if key == "pmf"
                else boot[name][key]
                if has_ci
                else profile[key]
            )
            np.testing.assert_allclose(
                np.array(profile[key], float),
                np.array(reference, float),
                rtol=0,
                atol=1e-8 if key == "pmf" else 0,
                equal_nan=True,
            )
        for i, center in enumerate(profile["centers"]):
            rows.append(
                dict(
                    coordinate=name,
                    center=center,
                    pmf_kcal_mol=profile["pmf"][i],
                    lower_95=profile["lower_95"][i],
                    upper_95=profile["upper_95"][i],
                    raw_frames=int(counts[i]),
                    weight_ess=profile["ess"][i],
                    probability_mass=profile["mass"][i],
                    zero_probability=profile["mass"][i] == 0,
                    low_ess=bool(0 < ess[i] < 10),
                    maximum_frame_fraction=expected["maximum_frame_weight_fraction"][i],
                )
            )
        finite = np.array(profile["pmf"], float)
        peak = int(np.nanargmax(finite))
        checks[name] = dict(
            bins=len(counts),
            occupied_bins=int(occupied.sum()),
            zero_probability_centers=np.array(profile["centers"])[~occupied].tolist(),
            low_ess_centers=[
                r["center"] for r in rows if r["coordinate"] == name and r["low_ess"]
            ],
            maximum_kcal_mol=float(finite[peak]),
            maximum_center=profile["centers"][peak],
            fixed_peak_lower_95=profile["lower_95"][peak],
            fixed_peak_upper_95=profile["upper_95"][peak],
        )
    write_json(
        HERE / f"full_profiles_{publication_kind}.json",
        dict(metadata=results, bins=rows),
    )
    with (HERE / f"support_by_bin_{publication_kind}.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12})
    for names, stem in [
        (("hard", "BGP"), "relay_full_hard_vs_bgp_latest146_20261129_1800"),
        (("BGP",), "relay_full_bgp_latest146_20261129_1800"),
    ]:
        stem += "_" + publication_kind
        fig, axes = plt.subplots(
            3,
            1,
            figsize=(12, 9.8),
            sharex=True,
            gridspec_kw={"height_ratios": [3.4, 1, 1]},
        )
        for name in names:
            p = results["profiles"][name]
            x = np.array(p["centers"])
            y = np.array(p["pmf"], float)
            color = COLORS[name]
            label = "Fixed smooth BGP" if name == "BGP" else "Hard nearest-segment"
            axes[0].plot(x, y, "o-", color=color, ms=4, lw=1.6, label=label)
            axes[0].fill_between(
                x,
                np.array(p["lower_95"], float),
                np.array(p["upper_95"], float),
                color=color,
                alpha=0.17,
            )
            low = (np.array(p["ess"], float) > 0) & (np.array(p["ess"], float) < 10)
            axes[0].plot(x[low], y[low], "D", mfc="white", mec=color, ms=7)
            for axis, key in [(axes[1], "counts"), (axes[2], "ess")]:
                values = np.array(p[key], float)
                axis.plot(
                    x,
                    np.where(values > 0, values, np.nan),
                    "o-",
                    color=color,
                    ms=3,
                    lw=1,
                )
                axis.set_yscale("log")
            empty = np.array(p["counts"]) == 0
            axes[1].plot(x[empty], np.full(empty.sum(), 0.65), "x", color=color, ms=5)
        axes[0].set_ylabel("Native-reference PMF (kcal/mol)")
        axes[0].legend(loc="upper left", frameon=False)
        axes[0].set_ylim(-3, 31)
        axes[1].set_ylabel("Raw frames")
        axes[1].set_ylim(bottom=0.4)
        axes[2].set_ylabel("Weight ESS")
        axes[2].axhline(10, color="0.4", ls=":", lw=1)
        axes[2].set_xlabel("Normalized path progress, s")
        axes[2].set_xlim((-0.25, 1.25) if len(names) == 2 else (0, 1))
        for ax in axes:
            ax.grid(alpha=0.16)
            ax.spines[["top", "right"]].set_visible(False)
        title = (
            "Full relay PMF: hard and fixed smooth BGP"
            if len(names) == 2
            else "Full relay PMF: fixed smooth BGP coordinate"
        )
        fig.suptitle(
            title
            + "\n146 histories · 143,200 frames · 300 K · accepted 29 Nov 18:00 source freeze",
            fontsize=16,
            y=0.98,
        )
        ci_caption = (
            "Bands: 200 matched paired MBAR refits, contiguous 5 ps blocks; conditional pointwise 95% intervals."
            if has_ci
            else "Point estimates only: new controls retain one 5 ps block each; the fixed uncertainty procedure requires two."
        )
        caption = (
            ci_caption + "\n"
            "Each coordinate retains its own first reference cell at s = 0.0125; heights use different coordinate densities.\n"
            "Open diamonds: weight ESS < 10. Crosses: zero-probability bins (PMF and CI undefined). ESS is not independent sample count.\n"
            "BGP compresses endpoint fluctuations; provisional diagnostic, not a validated barrier. All 24 new two-CV controls are included at accepted 10 ps; 28 three-CV histories remain ineligible."
        )
        fig.text(0.08, 0.018, caption, fontsize=10, va="bottom", linespacing=1.5)
        fig.subplots_adjust(left=0.095, right=0.98, top=0.88, bottom=0.18, hspace=0.13)
        for suffix in ("png", "pdf"):
            path = HERE / f"{stem}.{suffix}"
            fig.savefig(path, dpi=220)
            destination = CAMPAIGN / "plots" / path.name
            if destination.exists():
                raise FileExistsError(destination)
            shutil.copy2(path, destination)
        plt.close(fig)
    from plot_overlap import publish_overlap

    publish_overlap(point, cached, frames["BGP"], HERE, CAMPAIGN)
    after = {str(p): digest(p) for p in sources}
    assert before == after, "Immutable source changed during publication"
    write_json(
        HERE / f"acceptance_{publication_kind}.json",
        dict(
            process_complete=True,
            no_new_mbar_fit=True,
            no_new_bootstrap=True,
            original_artifacts_unchanged=True,
            states=146,
            frames=143200,
            source_sha256=before,
            checks=checks,
            sampling_converged=False,
            interval_scope="Matching paired200 conditional pointwise95%; not selectedmaximum CI"
            if has_ci
            else "Unavailable at current one-retained-block/new-control horizon",
            verification="Exact point/CI array equality; raw count equality; weighted mass/ESS recomputed from cached weights",
        ),
    )
    write_json(
        HERE / "artifact_sha256.json",
        {p.name: digest(p) for p in sorted(HERE.iterdir()) if p.is_file()},
    )
    LOGGER.info("Published full profiles and verified all original input hashes")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
