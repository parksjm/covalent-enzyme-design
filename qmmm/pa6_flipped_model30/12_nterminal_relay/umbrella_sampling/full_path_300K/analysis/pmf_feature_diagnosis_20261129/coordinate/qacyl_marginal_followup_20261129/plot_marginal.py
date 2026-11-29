"""Show physical marginal support and chemical branches without density smoothing."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Plot unchanged bin estimates, conditional owners and coordinate spread."""
    data = json.loads((HERE / "physical_qacyl_marginal.json").read_text())
    table = data["records"]
    arrays = np.load(HERE / "physical_qacyl_marginal.npz")
    x = arrays["centers_A"]
    fig, axes = plt.subplots(
        2, 2, figsize=(12.8, 8.5), layout="constrained", sharex=True
    )
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 10})
    ax = axes[0, 0]
    ax.plot(x, arrays["free_energy_kcal_mol"], "o-", color="#236d9f", ms=3.5, lw=1.3)
    unsupported = arrays["ess"] < 20
    ax.scatter(
        x[unsupported],
        arrays["free_energy_kcal_mol"][unsupported],
        s=35,
        facecolors="none",
        edgecolors="#be5034",
        label="weight ESS<20",
    )
    peak = data["between_contact_modes_maximum"]
    ax.axvline(peak["center_A"], ls=":", color=".45", lw=1)
    ax.set(
        title="A  Direct bond-exchange marginal · point estimates",
        ylabel="Cell free energy vs E–S basin (kcal/mol)",
    )
    ax.legend(frameon=False)
    ax = axes[0, 1]
    for j, (name, color) in enumerate(
        [("OG1", "#bc5037"), ("Nterm", "#598344"), ("Nsub", "#236d9f")]
    ):
        ax.plot(
            x,
            arrays["native_owner_fractions"][:, j],
            "o-",
            ms=3,
            lw=1.2,
            label=name,
            color=color,
        )
    ax.set(
        ylim=(-0.02, 1.03),
        ylabel="Conditional HG1-owner probability",
        title="B  Native nearest HG1 owner within each acyl bin",
    )
    ax.legend(frameon=False)
    ax = axes[1, 0]
    for field, label, color in [
        ("q_act_p10_p50_p90_A", r"$q_{act}$", "#598344"),
        ("q_del_p10_p50_p90_A", r"$q_{del}$", "#81599b"),
    ]:
        spread = np.array([row.get(field, [np.nan] * 3) for row in table])
        ax.fill_between(x, spread[:, 0], spread[:, 2], alpha=0.16, color=color)
        ax.plot(x, spread[:, 1], "o-", ms=3, lw=1.2, label=label, color=color)
    ax.set(
        ylabel="Conditional coordinate spread (Å)",
        title="C  Weighted medians and p10–p90 spreads",
    )
    ax.legend(frameon=False)
    ax = axes[1, 1]
    ax.semilogy(x, arrays["counts"], ".-", color=".55", label="Raw observations")
    ax.semilogy(x, arrays["ess"], "o-", ms=3, color="#236d9f", label="Frame-weight ESS")
    ax.semilogy(
        x,
        [row.get("source_history_effective_count", np.nan) for row in table],
        "s-",
        ms=3,
        color="#b37533",
        label="Effective source-history count",
    )
    ax.set(
        ylabel="Support (different quantities)",
        title="D  Weighted support and lineage concentration",
    )
    ax.legend(frameon=False, fontsize=8)
    for ax in axes.flat:
        ax.set(
            xlim=(arrays["edges_A"][0], arrays["edges_A"][-1]),
            xlabel=r"$q_{acyl}=d(C,N_{sub})-d(C,OG1)$ (Å)",
        )
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(
        "Physical q_acyl marginal · all122 histories /135,200 observations\nFixed0.10Å bins; same frozen global MBAR weights; no fit, smoothing or transferred interval",
        fontsize=14,
    )
    fig.supxlabel(
        "F(q)=−kT ln[p(q)×0.10Å/P(E–S contact basin)], T=300K. Conditional owner populations expose chemistry hidden by projection.\nA marginal maximum is not a converged activation free energy; support metrics do not establish temporal independence.",
        fontsize=9,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"physical_qacyl_marginal.{suffix}", dpi=220)


if __name__ == "__main__":
    main()
