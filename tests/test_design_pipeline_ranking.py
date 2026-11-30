"""Check paired geometric ranking keeps failed chemistry out of eligible leads."""

from __future__ import annotations

from pathlib import Path

import pytest

from nyl12_covalent.design_pipeline_ranking import rank_models


def test_matched_seeds_and_chemistry_gate_precede_geometric_rank() -> None:
    report = {"native": {"cases": []}, "Amber": []}
    for candidate, counts, valid in [
        ("WT", [4, 4], True),
        ("lead", [4, 3], True),
        ("invalid", [4, 4], False),
        ("partial", [4], True),
    ]:
        for seed, count in enumerate(counts):
            cid = f"{candidate}_{seed}"
            report["native"]["cases"].append(
                {
                    "case": cid,
                    "sites": [{"summary": {"native_protomer_aligned_ipsae2": 0.02}}]
                    * 4,
                }
            )
            report["Amber"].append(
                {
                    "case": cid,
                    "status": "completed",
                    "cohort_attributes": {"candidate": candidate, "seed": seed},
                    "force_converged": True,
                    "chemical_after_accepted": valid,
                    "endpoint_assembly_accepted": True,
                    "after_AB": count,
                }
            )
    rows = rank_models(report)
    assert [row["candidate"] for row in rows] == ["WT", "lead", "invalid", "partial"]
    assert rows[0]["native_protomer_ipsae2_mean"] == 0.02
    assert rows[2]["paired_accepted"] is False
    report["Amber"][-1]["cohort_attributes"] = {"candidate": "WT", "seed": 0}
    with pytest.raises(ValueError, match="Duplicate"):
        rank_models(report)


def test_publishes_sequence_free_comparison_from_real_receipts(
    tmp_path: "Path",
) -> None:
    import json
    from nyl12_covalent.design_pipeline_ranking import publish_ranking

    receipt = tmp_path / "receipt.json"
    receipt.write_text(json.dumps({"endpoint_assembly_accepted": True}))
    report = {"status": "completed", "native": {"cases": []}, "Amber": []}
    for seed in [1, 2]:
        cid = f"WT_{seed}"
        report["native"]["cases"].append(
            {
                "case": cid,
                "sites": [{"summary": {"native_protomer_aligned_ipsae2": 0.03}}] * 4,
            }
        )
        report["Amber"].append(
            {
                "case": cid,
                "status": "completed",
                "receipt": str(receipt),
                "cohort_attributes": {"candidate": "WT", "seed": seed},
                "force_converged": True,
                "chemical_after_accepted": True,
                "after_AB": 4,
            }
        )
    path = tmp_path / "final.json"
    path.write_text(json.dumps(report))
    assert publish_ranking(path, tmp_path)[0]["paired_accepted"] is True
    assert (tmp_path / "geometric_ranking.csv").exists()
    assert (
        json.loads((tmp_path / "geometric_ranking.json").read_text())[
            "claims_improved_activity"
        ]
        is False
    )
