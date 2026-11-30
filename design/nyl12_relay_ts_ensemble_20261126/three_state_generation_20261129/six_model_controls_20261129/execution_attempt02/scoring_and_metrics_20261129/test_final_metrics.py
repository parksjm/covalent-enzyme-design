"""Tests of final metrics, biological numbering and failure publication."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

from test_metrics import HERE, load

sys.path.insert(0, str(HERE))


def pdb_line(chain: str, residue: int) -> str:
    return f"ATOM      1  OG1 THR {chain}{residue:4d}      12.345  23.456  34.567  1.00 42.00           O\n"


def test_biological_identity_and_fail_closed(tmp_path: Path) -> None:
    m = load("biological_views")
    source = tmp_path / "source.pdb"
    source.write_text(pdb_line("A", 113) + pdb_line("E", 1))
    target = tmp_path / "view.pdb"
    receipt = m.export_biological(source, target)
    assert receipt["mature_local_to_biological"]["E:1"] == "E:233"
    assert receipt["biological_to_mature_local"]["E:233"] == "E:1"
    assert target.read_text().splitlines()[1][22:26] == " 233"
    m.export_biological(source, target)
    target.write_text("different")
    with pytest.raises(ValueError, match="Existing"):
        m.export_biological(source, target)
    source.write_text(pdb_line("E", 233))
    with pytest.raises(ValueError, match="Unexpected"):
        m.export_biological(source, target)
    source.write_text("END\n")
    with pytest.raises(ValueError, match="Missing"):
        m.export_biological(source, target)


def test_final_pending_complete_and_score_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    m = load("final_metrics")
    renderer = load("render_metrics")
    out = tmp_path / "out"
    out.mkdir()
    amber = tmp_path / "amber"
    amber.mkdir()
    assessments = list(HERE.parent.glob("*/assessment.json"))
    for source in assessments:
        target = tmp_path / source.parent.name
        target.mkdir()
        (target / "assessment.json").write_bytes(source.read_bytes())
        (target / "native_prediction.json").write_bytes(
            source.with_name("native_prediction.json").read_bytes()
        )
    monkeypatch.setattr(renderer, "OUT", out)
    monkeypatch.setattr(renderer, "RUN", tmp_path)
    renderer.main()
    job = out / "job"
    job.mkdir()
    (job / "status.json").write_text('{"exit_status": 0}')
    monkeypatch.setattr(m, "OUT", out)
    monkeypatch.setattr(m, "RUN", tmp_path)
    monkeypatch.setattr(m, "AMBER", amber)
    monkeypatch.setattr(m, "journal", lambda *_: None)
    monkeypatch.setattr(
        m.subprocess, "run", lambda *a, **kw: SimpleNamespace(returncode=0)
    )
    assert m.collect()["status"] == "pending"
    for source in assessments:
        case = source.parent.name
        path = amber / case
        path.mkdir()
        data = json.loads(source.read_text())
        assigned = [s["gate_assignment"] for s in data["sites"]]
        gate = {
            "target_phi_sign": 1,
            "all_amide_site_rows": data["all48"],
            "assigned_site_order": ["AE", "BF", "CG", "DH"],
            "assigned": assigned,
            "assigned_ab_count": data["positive_phi_AB_assigned"],
        }
        acceptance = {
            "postprocess": {"snapshots": {"before": gate, "after": gate}},
            "force_converged": True,
            "chemical_after_accepted": True,
            "relaxation": {},
        }
        (path / "scientific_acceptance.json").write_text(json.dumps(acceptance))
        for state in ["before", "after"]:
            canonical = path / "postprocess/canonical_before_after" / f"{case}_{state}"
            canonical.mkdir(parents=True)
            (canonical / "canonical_mature_local.pdb").write_text(pdb_line("E", 1))
    result = m.collect()
    assert result["status"] == "completed"
    assert len(result["Amber"]) == 6
    assert len((out / "combined_sites48.csv").read_text().splitlines()) == 49
    assert len(list((out / "inspection").glob("*/*biological_Thr233.pdb"))) == 12
    import runpy
    import types

    loaded, commands = [], []
    stub = types.ModuleType("pymol")

    def atom_coords(selection: str) -> list[float]:
        if "resi 113" in selection:
            return [-1.0, 1.0, 0.0]
        if "resi 186" in selection:
            return [1.0, 1.0, 0.0]
        return [0.0, -1.0, 0.0]

    methods = {
        name: (lambda *args, _name=name: commands.append((_name, args)))
        for name in [
            "reinitialize",
            "bg_color",
            "set",
            "hide",
            "show",
            "disable",
            "enable",
            "color",
            "zoom",
            "set_view",
            "scene",
        ]
    }
    stub.cmd = SimpleNamespace(
        load=lambda path, name: loaded.append((Path(path), name)),
        get_atom_coords=atom_coords,
        get_view=lambda: [0.0] * 18,
        **methods,
    )
    monkeypatch.setitem(sys.modules, "pymol", stub)
    runpy.run_path(str(out / "inspection/inspect_all_models.py"))
    assert len(loaded) == 18
    assert all(path.exists() for path, _ in loaded)
    assert all(path.is_relative_to(out / "inspection") for path, _ in loaded)
    assert ("bg_color", ("white",)) in commands
    assert ("set", ("valence", 0)) in commands
    assert ("set", ("stick_radius", 0.2)) in commands
    assert commands[-2:] == [
        ("disable", ("all",)),
        ("enable", ("WT_seed_2026113001_after_biological",)),
    ]
    assert sum(name == "scene" and args[-1] == "store" for name, args in commands) == 72
    assert any(name == "color" and args[0] == "orange" for name, args in commands)
    assert any(name == "color" and args[0] == "cyan" for name, args in commands)
    rotations = [args[0][:9] for name, args in commands if name == "set_view"]
    assert rotations and all(
        rotation == [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
        for rotation in rotations
    )

    (out / "inspection/MANIFEST.sha256").unlink()
    (job / "status.json").write_text('{"exit_status": 1}')
    assert m.collect()["status"] == "completed_with_failures"


def test_reusable_native_case(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    m = load("native_case")
    runtime = tmp_path / "runtime.json"
    runtime.write_text("{}")
    qualification = tmp_path / "qualification.json"
    qualification.write_text("{}")
    case = tmp_path / "native_case"
    case.mkdir()
    source = next(HERE.parent.glob("*/native_prediction.json"))
    (case / "native_prediction.json").write_bytes(source.read_bytes())
    (case / "assessment.json").write_bytes(
        source.with_name("assessment.json").read_bytes()
    )
    monkeypatch.setattr(m, "verify_runtime", lambda *_: None)
    monkeypatch.setattr(m, "require_qualification", lambda *_: None)
    monkeypatch.setattr(m, "file_sha256", lambda *_: "sha")
    monkeypatch.setattr(m, "score_model_raw", lambda *a: {"status": "completed"})

    def mapping_run(command: list[str], **_: object) -> SimpleNamespace:
        Path(command[-1]).write_text("{}")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(m.subprocess, "run", mapping_run)
    result = m.score_case(
        case / "native_prediction.json",
        case / "assessment.json",
        tmp_path / "scores/native_case",
        runtime,
        qualification,
    )
    assert result["status"] == "completed"
    data = json.loads((case / "assessment.json").read_text())
    data["actual_seed"] = -1
    (case / "assessment.json").write_text(json.dumps(data))
    with pytest.raises(ValueError, match="seed differs"):
        m.score_case(
            case / "native_prediction.json",
            case / "assessment.json",
            tmp_path / "other/native_case",
            runtime,
            qualification,
        )


def test_final_cli_and_journal(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    m = load("final_metrics")
    monkeypatch.setattr(m, "collect", lambda: {"status": "completed"})
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "final_metrics.py",
            "--native-root",
            str(tmp_path),
            "--amber-root",
            str(tmp_path),
            "--output",
            str(tmp_path),
            "--expected-cases",
            "2",
        ],
    )
    m.main()
    calls = []
    monkeypatch.setattr(m.subprocess, "run", lambda *a, **k: calls.append(a[0]))
    m.journal("intent", "test")
    assert "--log" in calls[0]


def test_terminal_failed_cohort(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    m = load("final_metrics")
    renderer = load("render_metrics")
    out = tmp_path / "out"
    renderer.main(tmp_path, out, 2, allow_incomplete=True)
    manifest = tmp_path / "terminal.json"
    manifest.write_text(
        json.dumps(
            {
                "cases": [
                    {"case_id": "failed0", "status": "failed", "stage": "prediction"},
                    {"case_id": "failed1", "status": "failed", "stage": "nativeQC"},
                ]
            }
        )
    )
    monkeypatch.setattr(m, "TERMINAL_CASE_MANIFEST", manifest)
    monkeypatch.setattr(m, "EXPECTED_CASES", 2)
    monkeypatch.setattr(m, "OUT", out)
    monkeypatch.setattr(m, "RUN", tmp_path)
    monkeypatch.setattr(m, "journal", lambda *_: None)
    monkeypatch.setattr(
        m.subprocess, "run", lambda *a, **kw: SimpleNamespace(returncode=0)
    )
    result = m.collect()
    assert result["status"] == "completed_with_failures"
    assert not result["pending_Amber"]
    assert len(result["failures"]) == 2
    assert (out / "inspection/MANIFEST.sha256").exists()
