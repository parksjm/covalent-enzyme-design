"""Focused guards for six-case native scoring and full-site reporting."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace, ModuleType

import pytest

HERE = Path(__file__).resolve().parent


def load(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_criteria_and_direction_guards() -> None:
    m = load("render_metrics")
    good = {"d1": 3.2, "d2": 3.8, "d3": 3.8, "a_bd": 90.0, "herschlag_phi": 70.0}
    assert all(m.criteria(good, "A").values())
    assert not m.criteria({**good, "herschlag_phi": -90.0}, "B")["positive_phi"]
    assert not m.criteria({**good, "d3": 4.01}, "B")["d3"]
    assert (
        m.best_row(
            [{"site": "AE", "d1": 2.0, "ligand": "I", "carbonyl_c": "C1"}], "AE"
        )["d1"]
        == 2.0
    )
    with pytest.raises(ValueError, match="Expected one"):
        m.ipsae_site({"runs": {"chain_pairs": {"rows": []}}}, "A", "E", "I")


def synthetic_scores() -> dict:
    runs = {}
    for run, groups in [
        ("chain_pairs", list("ABCDEFGH")),
        ("protomers", ["A+E", "B+F", "C+G", "D+H"]),
        ("whole_protein", ["A+B+C+D+E+F+G+H"]),
    ]:
        runs[run] = {
            "rows": [
                {
                    "raw": {"chn1": group, "chn2": ligand},
                    "protein_aligned_ipsae": 0.4,
                    "ipsae12": 0.4,
                    "ipsae21": 0.7,
                }
                for group in groups
                for ligand in "IJKL"
            ]
        }
    return {"status": "completed", "runs": runs}


def test_render_complete_and_pending(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    m = load("render_metrics")
    out = tmp_path / "out"
    out.mkdir()
    for source in HERE.parent.glob("*/assessment.json"):
        dest = tmp_path / source.parent.name
        dest.mkdir()
        (dest / source.name).write_bytes(source.read_bytes())
        (dest / "native_prediction.json").write_bytes(
            source.with_name("native_prediction.json").read_bytes()
        )
    monkeypatch.setattr(m, "RUN", tmp_path)
    monkeypatch.setattr(m, "OUT", out)
    m.main()
    assert not json.loads((out / "native_full_metrics.json").read_text())[
        "scoring_completed"
    ]
    for source in HERE.parent.glob("*/assessment.json"):
        dest = out / "native_ipsae2" / source.parent.name
        dest.mkdir(parents=True)
        (dest / "scores.json").write_text(json.dumps(synthetic_scores()))
    m.main()
    report = json.loads((out / "native_full_metrics.json").read_text())
    assert report["scoring_completed"] and len(report["cases"]) == 6
    assert sum(c["positive_phi_AB_assigned"] for c in report["cases"]) == 2
    assert len((out / "native_sites24.csv").read_text().splitlines()) == 25


def test_native_adapter_success_and_qc_guard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    m = load("run_native")
    out = tmp_path / "out"
    out.mkdir()
    (out / "source_manifest.json").write_text("{}")
    qual = tmp_path / "analysis/ipsae2_qualification_20261128/numerical_attempt01"
    qual.mkdir(parents=True)
    (qual.parent / "runtime.json").write_text("{}")
    (qual / "qualification_acceptance.json").write_text("{}")
    monkeypatch.setattr(m, "ROOT", tmp_path)
    monkeypatch.setattr(m, "OUT", out)
    monkeypatch.setattr(m, "RUN", tmp_path)
    monkeypatch.setattr(m, "file_sha256", lambda _: "sha")
    monkeypatch.setattr(m, "verify_runtime", lambda _: None)
    monkeypatch.setattr(m, "require_qualification", lambda *_: None)
    monkeypatch.setattr(
        m.subprocess, "run", lambda *a, **k: SimpleNamespace(returncode=0)
    )
    monkeypatch.setattr(
        m, "poll_cases", lambda _: {"cases": {"x": {"status": "completed"}}}
    )
    for i in range(6):
        p = tmp_path / f"case{i}"
        p.mkdir()
        (p / "native_prediction.json").write_text(
            json.dumps(
                {
                    "exit_status": 0,
                    "candidate": "WT",
                    "actual_seed": i,
                    "prediction_cif": str(
                        tmp_path / "results/predictions/case/model_0.cif"
                    ),
                    "command": [str(tmp_path / "env/bin/boltz")],
                }
            )
        )
        (p / "assessment.json").write_text(
            json.dumps(
                {
                    "physically_accepted": True,
                    "protein_pairing": {
                        "physical_pairs_verified": True,
                        "protomer_groups": [
                            ["A", "E"],
                            ["B", "F"],
                            ["C", "G"],
                            ["D", "H"],
                        ],
                    },
                }
            )
        )
    m.main()
    assert (out / "native_status.json").exists()
    case = tmp_path / "case0/assessment.json"
    case.write_text('{"physically_accepted": false}')
    with pytest.raises(ValueError, match="QC rejected"):
        m.main()
