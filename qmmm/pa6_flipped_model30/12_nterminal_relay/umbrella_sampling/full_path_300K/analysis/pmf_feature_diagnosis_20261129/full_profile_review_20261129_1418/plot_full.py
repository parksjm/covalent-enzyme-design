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

HERE = Path(__file__).resolve().parent
DIAG = HERE.parent / "coordinate"
CAMPAIGN = HERE.parents[2]
FROZEN = CAMPAIGN / "analysis/refresh_20261129"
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
        DIAG / "results.json",
        DIAG / "support_by_bin.json",
        DIAG / "projected_frames.npz",
        FROZEN / "point.json",
        FROZEN / "bootstrap_100frames.json",
        FROZEN / "weights.npz",
        FROZEN / "analysis_request.json",
        CAMPAIGN / "plots/relay_progress_ordered_overlap_20261129.png",
        CAMPAIGN / "plots/relay_progress_ordered_overlap_20261129.json",
        Path(__file__).resolve(),
    ]
    before = {str(p): digest(p) for p in sources}
    results = json.loads(sources[0].read_text())
    frames = np.load(sources[2])
    point = json.loads(sources[3].read_text())
    boot = json.loads(sources[4].read_text())
    cached = np.load(sources[5])
    config = json.loads(sources[6].read_text())["config"]
    assert results["states"] == point["states"] == 122
    assert results["frames"] == point["frames"] == 135200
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
            reference = expected[key] if key == "pmf" else boot[name][key]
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
    write_json(HERE / "full_profiles.json", dict(metadata=results, bins=rows))
    with (HERE / "support_by_bin.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12})
    for names, stem in [
        (("hard", "BGP"), "relay_full_hard_vs_bgp_20261129_1418"),
        (("BGP",), "relay_full_bgp_20261129_1418"),
    ]:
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
            title + "\n122 histories · 135,200 frames · 300 K · frozen 29 Nov pool",
            fontsize=16,
            y=0.98,
        )
        caption = (
            "Bands: existing 200 paired MBAR refits, contiguous 5 ps blocks; conditional pointwise 95% intervals.\n"
            "Each coordinate retains its own first reference cell at s = 0.0125; heights use different coordinate densities.\n"
            "Open diamonds: weight ESS < 10. Crosses: zero-probability bins (PMF and CI undefined). ESS is not independent sample count.\n"
            "BGP compresses endpoint fluctuations (95.1% of global weight is outside hard 0–1); provisional diagnostic, not a validated barrier."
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
    after = {str(p): digest(p) for p in sources}
    assert before == after, "Immutable source changed during publication"
    write_json(
        HERE / "acceptance.json",
        dict(
            process_complete=True,
            no_new_mbar_fit=True,
            no_new_bootstrap=True,
            original_artifacts_unchanged=True,
            states=122,
            frames=135200,
            source_sha256=before,
            checks=checks,
            sampling_converged=False,
            interval_scope="Existing paired 200-refit conditional pointwise 95%; no uncertainty for selected maximum",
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
