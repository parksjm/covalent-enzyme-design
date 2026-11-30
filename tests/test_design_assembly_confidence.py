"""Verify physical grouping/direction and per-seed protein-only WT comparisons."""

from __future__ import annotations
from itertools import combinations
from typing import Any
from pathlib import Path
import json
import pytest
from nyl12_covalent.design_assembly_confidence import interface_rows, matched_tables


def fixture() -> tuple[dict[str, Any], list[dict[str, str]]]:
    sites = [
        {"physical_site": a + b, "native_alpha": a, "native_beta": b}
        for a, b in zip("ABCD", "EFGH", strict=True)
    ]
    chains = []
    for a, b in combinations("ABCDEFGH", 2):
        chains.append(
            {
                "protein_interface": True,
                "ipsae12": 0.4,
                "ipsae21": 0.2,
                "raw": {
                    "chn1": a,
                    "chn2": b,
                    "native_iptm12": "0.8",
                    "native_iptm21": "0.6",
                },
            }
        )
    groups = []
    for left, right in combinations(sites, 2):
        groups.append(
            {
                "protein_interface": True,
                "ipsae12": 0.3,
                "ipsae21": 0.1,
                "raw": {
                    "chn1": left["native_alpha"] + "+" + left["native_beta"],
                    "chn2": right["native_alpha"] + "+" + right["native_beta"],
                },
            }
        )
    return {
        "runs": {"chain_pairs": {"rows": chains}, "protomers": {"rows": groups}}
    }, sites


def test_four_intra_six_inter_and_component_directions() -> None:
    scores, sites = fixture()
    rows = interface_rows(scores, sites)
    assert len(rows) == 10
    assert sum(row["interface_kind"] == "intraprotomer" for row in rows) == 4
    inter = [row for row in rows if row["interface_kind"] == "interprotomer"][0]
    assert len(inter["chain_pair_components"]) == 4
    assert inter["ipsae2_12"] == 0.3
    assert inter["chain_pair_ipTM_12_mean"] == pytest.approx(0.75)
    with pytest.raises(ValueError, match="four verified"):
        interface_rows(scores, sites[:3])


def test_native_direction_reversal_and_matched_WT_means() -> None:
    scores, sites = fixture()
    row = scores["runs"]["protomers"]["rows"][0]
    row["raw"]["chn1"], row["raw"]["chn2"] = row["raw"]["chn2"], row["raw"]["chn1"]
    rows = interface_rows(scores, sites)
    inter = [row for row in rows if row["interface_kind"] == "interprotomer"][0]
    assert inter["ipsae2_12"] == 0.1
    values = []
    for candidate, seed, shift in [
        ("WT", 3, 0.0),
        ("design", 3, 0.05),
        ("design", 4, 0.0),
    ]:
        for index, row in enumerate(rows):
            values.append(
                {
                    "case": f"{candidate}{seed}",
                    "candidate": candidate,
                    "seed": seed,
                    **row,
                    "ipsae2_12": row["ipsae2_12"] + shift,
                }
            )
    flat, summary = matched_tables(values)
    design = [row for row in flat if row["candidate"] == "design" and row["seed"] == 3]
    assert design[0]["ipsae2_12_minus_matched_WT"] == pytest.approx(0.05)
    assert all(row["matched_WT_available"] is False for row in flat if row["seed"] == 4)
    aggregate = next(
        row
        for row in summary
        if row["candidate"] == "design"
        and row["interface_kind"] == "interprotomer"
        and row["physical_interface"] == "ALL_INTERFACES_SAME_TYPE"
    )
    assert aggregate["independent_seed_count"] == 2
    assert aggregate["ipsae2_12_minus_matched_WT"] is None


def test_publication_retains_missing_direction_and_excludes_ligands(
    tmp_path: Path,
) -> None:
    from nyl12_covalent.design_assembly_confidence import publish_confidence

    scores, sites = fixture()
    scores["runs"]["chain_pairs"]["rows"][0]["raw"]["native_iptm12"] = "NA"
    scores["runs"]["chain_pairs"]["rows"].append({"protein_interface": False})
    report = {"native": {"cases": []}, "cohort_attributes": {}}
    for cid, candidate in [
        ("WT3", "WT"),
        ("design3", "design"),
        ("missing3", "missing"),
    ]:
        report["native"]["cases"].append(
            {"case": cid, "sites": [{"summary": row} for row in sites]}
        )
        report["cohort_attributes"][cid] = {
            "candidate": candidate,
            "seed": 3,
            "profile_ids": [],
        }
        if cid != "missing3":
            folder = tmp_path / "scores" / cid
            folder.mkdir(parents=True)
            (folder / "scores.json").write_text(json.dumps(scores))
    path = tmp_path / "report.json"
    path.write_text(json.dumps(report))
    result = publish_confidence(path, tmp_path / "scores", tmp_path / "output")
    assert len(result["rows"]) == 20
    assert result["missing_native_scores"] == ["missing3"]
    assert any(row["chain_pair_ipTM_12_mean"] is None for row in result["rows"])
    assert (tmp_path / "output/native_protein_interfaces_matched_WT.csv").exists()
    assert result["composite_score"] is False
