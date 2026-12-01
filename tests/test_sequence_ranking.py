"""Tests for matched-seed structural aggregation and missing-data handling."""

from __future__ import annotations

from copy import deepcopy

import pytest

from nyl12_covalent.sequence_ranking import build_ranking, counts, fronts
from nyl12_covalent.sequence_ranking_normalize import best_site, normalize, number, tier

SEEDS = ["1", "2"]


def amide(**updates: object) -> dict:
    """Create a chemically valid positive-phi tier-A observation."""
    return {
        "ligand": "I",
        "carbonyl_c": "C1",
        "carbonyl_o": "O1",
        "leaving_n": "N1",
        "amide_geometry_valid": True,
        "d1": 3.0,
        "d2": 3.4,
        "d3": 3.5,
        "a_bd": 100.0,
        "herschlag_phi": 90.0,
        **updates,
    }


def snapshot() -> dict:
    """Create two seeds each for WT and one candidate, with four nested sites."""
    cases, amides, scores, pairs = [], [], [], []
    for candidate in ("WT", "design"):
        for seed in SEEDS:
            case = candidate + seed
            cases.append(
                {
                    "case": case,
                    "candidate": candidate,
                    "seed": seed,
                    "informative_alias": candidate,
                    "native_physically_accepted": True,
                    "force_converged": "True",
                    "chemical_accepted": True,
                    "assembly_accepted": True,
                    "native_confidence_protein_iptm": 0.7,
                    "amber": "completed",
                    "prediction": "completed",
                }
            )
            for stage in ("native", "Amber_relaxed"):
                for site in ("AE", "BF", "CG", "DH"):
                    amides.append(
                        {
                            "case": case,
                            "stage": stage,
                            "site": site,
                            **amide(),
                            "monomer_boundary": [1, 2],
                            "hypothetical_fragment_lengths": [1, 3],
                        }
                    )
            for ligand in "IJKL":
                scores.append(
                    {
                        "case": case,
                        "group_kind": "contact5",
                        "ligand_native": ligand,
                        "score_12": 0.1,
                    }
                )
            for a, b in ("AB", "AC", "AD", "BC", "BD", "CD"):
                pairs.append(
                    {"case": case, "chn1": a, "chn2": b, "ipsae12": 0.2, "ipsae21": 0.3}
                )
    return {
        "schema_version": 1,
        "target_phi_sign": 1,
        "tables": {"cases_wide.csv": cases, "all_amide_assignments.csv": amides},
        "native_group_scores": scores,
        "native_alpha_pairs": pairs,
    }


def test_tier_sign_thresholds_and_missing() -> None:
    assert tier(amide()) == "A"
    assert tier(amide(d1=3.4)) == "B"
    for row in (
        amide(herschlag_phi=-90),
        amide(amide_geometry_valid="False"),
        amide(d2=None),
        amide(a_bd=50),
    ):
        assert tier(row) == "reject"
    assert number("nan") is None
    assert number("") is None
    assert number(0) == 0


def test_selection_uses_all_amides_not_nearest_d1() -> None:
    wrong = amide(d1=2.0, herschlag_phi=-90.0)
    best = best_site([wrong, amide(), amide(d1=3.4)])
    assert best["tier"] == "A"
    assert best["tested_amides"] == 3
    assert best_site([])["tier"] is None


def test_seed_case_site_unit_and_registers() -> None:
    data = snapshot()
    data["tables"]["all_amide_assignments.csv"].append(
        {"case": "design1", "stage": "native", "site": "AE", **amide(d1=3.4)}
    )
    cases = normalize(data, SEEDS)
    assert len(cases) == 4
    case = next(c for c in cases if c["case"] == "design1")
    assert counts(case, "native", ("A", "B")) == 4
    assert len(case["sites"]) == 8
    assert case["sites"][0]["monomer_boundary"] == [1, 2]
    assert case["alpha_min_direction_mean"] == pytest.approx(0.2)
    result = build_ranking(data, SEEDS)
    assert len(result["ranked"]) == 1
    assert result["ranked"][0]["total_AB"] == 8
    assert not result["WT_benchmark"][0]["reasons"]
    assert not result["ranked"][0]["experimental_eligible"]


def test_missing_seed_never_dropped_or_zero_imputed() -> None:
    data = snapshot()
    data["tables"]["cases_wide.csv"] = [
        r for r in data["tables"]["cases_wide.csv"] if r["case"] != "design2"
    ]
    result = build_ranking(data, SEEDS)
    assert not result["ranked"]
    row = result["rejections"][0]
    assert row["worst_seed_AB"] is None
    assert row["state"] == "pending"
    assert "missing_required_seed" in row["reasons"]


def test_missing_confidence_and_failed_gate() -> None:
    data = snapshot()
    data["native_group_scores"][0]["score_12"] = ""
    data["tables"]["cases_wide.csv"][-1]["chemical_accepted"] = False
    result = build_ranking(data, SEEDS)
    assert result["WT_benchmark"][0]["contact5_worst_seed_mean"] is None
    assert result["rejections"][0]["state"] == "failed"
    assert "chemical_accepted_failed" in result["rejections"][0]["reasons"]


def test_pareto_layers_and_tradeoffs() -> None:
    rows = [{"a": 2, "b": 1}, {"a": 1, "b": 2}, {"a": 1, "b": 1}, {"a": 0, "b": 0}]
    fronts(rows, ["a", "b"])
    assert [r["pareto_front"] for r in rows] == [1, 1, 2, 3]


def test_common_reference_rmsd_and_global_exclusion() -> None:
    data = snapshot()
    rows = [
        {
            "model": c["case"],
            "state": "Amber",
            "parent": "maximum_bin_primary_01",
            "site": s,
            "symmetry_after_backbone_fit_A": 1.2,
        }
        for c in data["tables"]["cases_wide.csv"]
        for s in ("AE", "BF", "CG", "DH")
    ]
    result = build_ranking(data, SEEDS, rows)
    assert result["ranked"][0]["catalytic_RMSD"] == 1.2
    assert "negative_catalytic_RMSD" in result["objectives_maximize"]
    assert build_ranking(data, SEEDS, rows[:-1])["excluded_objectives"]
    with pytest.raises(ValueError, match="Duplicate common"):
        build_ranking(data, SEEDS, rows + rows[:1])


@pytest.mark.parametrize(
    "kind",
    ["schema", "sign", "seed", "duplicate_case", "register", "duplicate_ligand", "WT"],
)
def test_reject_invalid_snapshot(kind: str) -> None:
    data = deepcopy(snapshot())
    if kind == "schema":
        data["schema_version"] = 4
    elif kind == "sign":
        data["target_phi_sign"] = -1
    elif kind == "seed":
        data["tables"]["cases_wide.csv"][0]["seed"] = "bad"
    elif kind == "duplicate_case":
        data["tables"]["cases_wide.csv"].append(data["tables"]["cases_wide.csv"][0])
    elif kind == "register":
        data["tables"]["all_amide_assignments.csv"][0]["monomer_boundary"] = [2, 3]
    elif kind == "duplicate_ligand":
        data["native_group_scores"].append(data["native_group_scores"][0])
    else:
        data["tables"]["cases_wide.csv"] = [
            r for r in data["tables"]["cases_wide.csv"] if r["candidate"] != "WT"
        ]
    with pytest.raises(ValueError):
        build_ranking(data, SEEDS)


def test_acceptance_overlay_exact_case_and_conflicts(tmp_path) -> None:
    import json
    from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance

    data = snapshot()
    row = data["tables"]["cases_wide.csv"][0]
    row["force_converged"] = ""
    receipt = {
        "case": "WT1",
        "native_accepted": True,
        "force_converged": True,
        "chemical_after_accepted": True,
        "endpoint_assembly_accepted": True,
    }
    path = tmp_path / "receipt.json"
    report = tmp_path / "report.json"
    path.write_text(json.dumps(receipt))
    report.write_text(json.dumps({"Amber": [{"case": "WT1", "receipt": str(path)}]}))
    assert len(overlay_acceptance(data, report)) == 2
    assert row["force_converged"] is True
    receipt["force_converged"] = False
    path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="Conflicting"):
        overlay_acceptance(data, report)
    receipt["case"] = "wrong"
    path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="case mismatch"):
        overlay_acceptance(data, report)


def test_actual_benchmark_geometry_and_acceptance() -> None:
    import json
    from pathlib import Path
    from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance

    root = Path(__file__).resolve().parents[1]
    source = root / "analysis/nyl12_design_metrics_20261130/metrics_authoritative.json"
    report = (
        root
        / "design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json"
    )
    if not source.exists() or not report.exists():
        pytest.skip("Frozen campaign evidence is not present")
    data = json.loads(source.read_text())
    overlay_acceptance(data, report)
    result = build_ranking(data, ["2026113003", "2026113004"])
    indexed = {r["candidate"]: r for r in result["ranked"]}
    assert indexed["tail_11"]["worst_seed_AB"] == 4
    assert indexed["tail_11"]["worst_seed_A"] == 2
    assert indexed["tail_28"]["worst_seed_AB"] == 4
    assert indexed["tail_28"]["worst_seed_A"] == 3
    assert not result["WT_benchmark"][0]["reasons"]


def test_cli_writes_frozen_evidence_and_never_fills_quota(
    tmp_path, monkeypatch
) -> None:
    import csv
    import importlib.util
    import json
    import sys
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "scripts/rank_nyl12_sequences.py"
    spec = importlib.util.spec_from_file_location("ranking_cli", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source, output = tmp_path / "input.json", tmp_path / "output"
    source.write_text(json.dumps(snapshot()))
    monkeypatch.setattr(
        sys,
        "argv",
        [str(path), "--input", str(source), "--output", str(output), "--seeds", *SEEDS],
    )
    module.main()
    result = json.loads((output / "ranking_authoritative.json").read_text())
    assert len(result["input"]["sha256"]) == 64
    assert (
        len(
            list(csv.DictReader((output / "panel_48_provisional_rank_only.csv").open()))
        )
        == 1
    )
    assert (output / "WT_benchmark.csv").exists()


def test_hamming_diversity_fronts_and_reproducibility() -> None:
    from nyl12_covalent.sequence_ranking_selection import diverse_order, hamming

    rows = [
        {"candidate": name, "pareto_front": front}
        for name, front in [("a", 1), ("b", 1), ("c", 1), ("d", 2)]
    ]
    sequences = {"a": "AAAA", "b": "AAAT", "c": "TTTT", "d": "GGGG"}
    assert hamming("AAAA", "AAAT") == 1
    with pytest.raises(ValueError):
        hamming("A", "AA")
    first = diverse_order(rows, sequences)
    assert [r["candidate"] for r in first] == ["a", "c", "b", "d"]
    assert first == diverse_order(rows, sequences)


def test_actual_private_pool_protections_and_ties(tmp_path) -> None:
    import json
    from pathlib import Path
    from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance
    from nyl12_covalent.sequence_ranking_selection import qualify_pool

    root = Path(__file__).resolve().parents[1]
    pool = (
        root
        / "design/nyl12_tail_pilot_20261129/generation_run01/deduplicated_pool.json"
    )
    manifest = (
        root / "design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json"
    )
    if not pool.exists():
        pytest.skip("Private audited pool unavailable")
    data = json.loads(
        (
            root / "analysis/nyl12_design_metrics_20261130/metrics_authoritative.json"
        ).read_text()
    )
    overlay_acceptance(
        data,
        root
        / "design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json",
    )
    result = build_ranking(data, ["2026113003", "2026113004"])
    qualified = qualify_pool(result, pool, manifest)
    assert qualified["sequence_count"] == 48
    assert qualified["protection_accepted"]
    assert all(r["structural_eligible"] for r in result["ranked"])
    assert len(qualified["panels"]["48"]) == 6
    records = json.loads(pool.read_text())
    chains = records[0]["sequence"].split(":")
    old = chains[0][0]
    chains[0] = ("A" if old != "A" else "G") + chains[0][1:]
    records[0]["sequence"] = ":".join(chains)
    altered = tmp_path / "private_pool.json"
    altered.write_text(json.dumps(records))
    with pytest.raises(ValueError):
        qualify_pool(result, altered, manifest)
    for i in (1, 2, 3):
        chains[i] = chains[0][0] + chains[i][1:]
    records[0]["sequence"] = ":".join(chains)
    altered.write_text(json.dumps(records))
    with pytest.raises(ValueError):
        qualify_pool(result, altered, manifest)
