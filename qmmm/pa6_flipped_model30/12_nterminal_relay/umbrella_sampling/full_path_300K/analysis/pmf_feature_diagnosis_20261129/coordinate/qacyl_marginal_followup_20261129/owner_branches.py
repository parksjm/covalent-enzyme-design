"""Expose native HG1 partitions that a physical marginal can integrate away."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from source.geometry import KT

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Display unconditional owner-partition masses under the same ES reference."""
    source = json.loads((HERE / "physical_qacyl_marginal.json").read_text())
    records = source["records"]
    centers = [row["center_A"] for row in records]
    result = {
        "reference": source["reference"],
        "semantics": "Unconditional owner partition F_j(q)=-kTln[P(q_bin AND HG1_owner=j)/P_ES]. The total is the log-sum of branches, not the sum or average of their free energies. Native nearest ownership is not a metastable-basin certification.",
        "records": [],
    }
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.7), layout="constrained")
    for name, color in [("OG1", "#bc5037"), ("Nterm", "#598344"), ("Nsub", "#236d9f")]:
        values = []
        for row in records:
            branch = row["native_HG1_owner"].get(name)
            value = (
                -KT * np.log(branch["mass"] / source["ES_contact_mass"])
                if branch is not None and branch["mass"] > 0
                else None
            )
            values.append(value)
        for ax in axes:
            ax.plot(
                centers,
                np.array(values, float),
                ".-",
                color=color,
                label="HG1 nearest " + name,
                lw=1.1,
                ms=4,
            )
        result[name] = values
    for row in records:
        if -0.95 <= row["center_A"] <= 0.85:
            result["records"].append(
                {
                    "q_acyl_A": row["center_A"],
                    "total_free_energy_kcal_mol": row["free_energy_kcal_mol"],
                    "owner_support": row["native_HG1_owner"],
                    "conditional_q_by_owner": row.get("conditional_q_by_owner", {}),
                }
            )
    for ax in axes:
        ax.plot(
            centers,
            [row["free_energy_kcal_mol"] for row in records],
            "ko-",
            ms=3,
            lw=1.3,
            label="All owners marginal",
        )
        ax.set(
            xlabel=r"$q_{acyl}$ (Å)",
            ylabel="Cell free energy vs same ES mass (kcal/mol)",
            ylim=(-2, 36),
        )
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set(xlim=(-3, 2.2), title="All observed bond-exchange coordinates")
    axes[1].set(
        xlim=(-0.25, 0.85),
        ylim=(12, 33),
        title="Owner change exposes the weakly supported branch",
    )
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(
        "HG1 owner partitions · no independent renormalization\nSame fixed0.10Å bins/globalweights/E–S reference; point estimates, no uncertainty interval",
        fontsize=13,
    )
    fig.supxlabel(
        "At q_acyl=.35Å the marginal is99.2% Nsub-owned, but one frame carries84.3% of its total weight.\nA lower marginal beyond the apparent maximum does not establish a converged chemical route.",
        fontsize=9,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"physical_qacyl_owner_branches.{suffix}", dpi=220)
    (HERE / "owner_branch_partitions.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
