"""Check descriptive contacts stay separate from native-only confidence/filtering."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nyl12_covalent.design_assembly_reporting import contact_matrix, publish_assembly


def pdb(path: Path, count: int = 8) -> None:
    """Write separated known CA geometry, including an ignored ligand CA name."""
    rows = []
    for index, chain in enumerate("ABCDEFGHI"[:count]):
        rows.append(
            f"ATOM  {index + 1:5d}  CA  ALA {chain}   1    {index * 5.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n"
        )
    path.write_text("".join(rows))


def test_symmetry_known_contacts_and_missing_chain_failure(tmp_path: Path) -> None:
    path = tmp_path / "model.pdb"
    pdb(path, 9)
    result = contact_matrix(path)
    assert result["CA_pairs_under8A"][0][1] == result["CA_pairs_under8A"][1][0] == 1
    assert result["CA_pairs_under8A"][0][2] == 0
    assert result["minimum_CA_distance_A"][0][1] == 5.0
    assert len(result["pairs"]) == 28
    pdb(path, 7)
    with pytest.raises(ValueError, match="Eight nonempty"):
        contact_matrix(path)


def test_publication_preserves_protein_directions_and_explicit_missing_score(
    tmp_path: Path,
) -> None:
    model = tmp_path / "model.pdb"
    pdb(model)
    score = tmp_path / "scores/one"
    score.mkdir(parents=True)
    (score / "scores.json").write_text(
        json.dumps(
            {
                "status": "completed",
                "runs": {
                    "chain_pairs": {
                        "rows": [
                            {"protein_interface": True, "ipsae12": 0.3, "ipsae21": 0.2},
                            {"protein_interface": False, "ipsae12": 0.1},
                        ]
                    }
                },
            }
        )
    )
    report = {
        "native": {
            "cases": [
                {"case": cid, "native_confidence": {"iptm": 0.5}}
                for cid in ["one", "missing"]
            ]
        },
        "Amber": [
            {
                "case": cid,
                "status": "completed",
                "receipt": "source_receipt",
                "biological_views": {
                    stage: {"source": str(model)} for stage in ["before", "after"]
                },
            }
            for cid in ["one", "missing"]
        ]
        + [{"status": "failed"}],
    }
    path = tmp_path / "report.json"
    path.write_text(json.dumps(report))
    result = publish_assembly(path, tmp_path / "scores", tmp_path / "output")
    confidence = result["cases"][0]["native_protein_confidence"]["rows"]
    assert len(confidence) == 1 and confidence[0]["ipsae21"] == 0.2
    assert (
        result["cases"][1]["native_protein_confidence"]["status"]
        == "missing_native_score"
    )
    assert result["new_composite_ranking"] is False
    assert (tmp_path / "output/protein_pair_contacts.csv").exists()
