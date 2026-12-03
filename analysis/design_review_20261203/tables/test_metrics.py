"""Validate exported identities, scientific gates and independent numeric metrics."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from build_metrics import CONFIDENCE, read_csv, sequence

HERE = Path(__file__).resolve().parent


def test_sequence_identity_gate() -> None:
    """Reject changed sequence identity and incompatible chain lengths."""
    metadata = {"alpha_sequence": "A" * 232, "beta_sequence": "T" * 96}
    expected = hashlib.sha256(("A" * 232 + "T" * 96).encode()).hexdigest()
    assert len(sequence(metadata, expected)) == 328
    with pytest.raises(ValueError, match="disagrees"):
        sequence(metadata, "0" * 64)
    with pytest.raises(ValueError, match="232"):
        sequence({"alpha_sequence": "A", "beta_sequence": "T"}, expected)


def test_complete_accepted_export_includes_both_wt_seeds() -> None:
    """No complete accepted case can disappear because its geometry is poor."""
    rows = read_csv(HERE / "model_metrics.csv")
    source = read_csv(HERE / "input_snapshot/paired_cases.csv")
    assert {r["case"] for r in rows} == {
        r["case"] for r in source if r["state"] == "complete"
    }
    assert len(rows) == 608
    assert len(rows[0]) <= 100
    assert {r["seed"] for r in rows if r["candidate"] == "WT"} == {
        "2026113003",
        "2026113004",
    }
    verified = {
        r["candidate"]: r["protection_status"]
        for r in read_csv(HERE / "input_snapshot/all_sequence_status.csv")
    }
    assert all(
        row["protection_status"]
        == (
            "not_applicable_WT"
            if row["candidate"] == "WT"
            else verified[row["candidate"]]
        )
        for row in rows
    )
    expected = {r["case"]: r for r in source}
    for row in rows:
        assert len(row["precursor_sequence_1_328"]) == 328
        assert (
            row["sequence_sha256"]
            == hashlib.sha256(row["precursor_sequence_1_328"].encode()).hexdigest()
        )
        assert (
            row["Amber_backbone_RMSD_maximum_bin_primary_01"]
            == expected[row["case"]]["Amber_backbone_RMSD_maximum_bin_primary_01"]
        )
        for flag in (
            "native_physically_accepted",
            "force_converged",
            "chemical_accepted",
            "assembly_accepted",
        ):
            assert row[flag] == "True"
        for key in CONFIDENCE:
            column = {"iptm": "boltz_iptm", "protein_iptm": "boltz_protein_iptm"}.get(
                key, f"native_{key}"
            )
            assert float(row[column]) >= 0
        for site in ("AE", "BF", "CG", "DH"):
            for key in ("d1", "d2", "d3", "a_bd", "herschlag_phi"):
                assert isinstance(float(row[f"{site}_{key}"]), float)
    assert any(r["AB_sites"] == "0" for r in rows)
    assert any(float(r["AE_herschlag_phi"]) < 0 for r in rows)


def test_directional_and_explicit_missing_scores() -> None:
    """Retain every interface direction and undefined-contact status."""
    interfaces = read_csv(HERE / "protein_interfaces.csv")
    assert len(interfaces) == 608 * 16
    assert {r["interface_kind"] for r in interfaces} == {
        "intraprotomer",
        "interprotomer",
        "alpha_alpha",
    }
    for row in interfaces:
        float(row["ipsae2_12"])
        float(row["ipsae2_21"])
        assert "->" in row["direction12"] and "->" in row["direction21"]
    groups = read_csv(HERE / "native_ligand_contacts.csv")
    assert {r["group_kind"] for r in groups} == {
        "contact5",
        "contact8",
        "all8",
        "native_protomer",
        "native_pair_all",
        "individual",
    }
    missing = [
        r for r in groups if r["score_status"] == "undefined_empty_contact_group"
    ]
    assert missing and all(r["score_12"] == "" for r in missing)


def test_rebuild_from_pinned_sources(tmp_path: Path) -> None:
    """Exercise the full source-pinned builder independently of existing output."""
    import json
    from build_metrics import build

    provenance = json.loads((HERE / "provenance.json").read_text())
    root = HERE.parents[2]
    build(Path(provenance["ranking_snapshot"]), tmp_path, root)
    rebuilt = read_csv(tmp_path / "model_metrics.csv")
    existing = read_csv(HERE / "model_metrics.csv")
    assert rebuilt == existing
