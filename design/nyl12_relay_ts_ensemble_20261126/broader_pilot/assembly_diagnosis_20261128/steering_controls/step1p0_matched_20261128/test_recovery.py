"""Verify immutable prepared inputs and Amber path-limit recovery."""

from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "source/src"))
import resume_prepared as MOD  # noqa: E402
from nyl12_covalent.amber_relative_paths import relative_amber_argv  # noqa: E402


def prepared(tmp_path: Path) -> Path:
    result = tmp_path / "prepared"
    for name in ("system/complex.prmtop", "system/complex.rst7", "minimization/min.in"):
        path = result / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("original immutable " + name)
    return result


def test_relative_paths_preserve_file_identity(tmp_path: Path) -> None:
    work = tmp_path / ("nested_" * 35) / "minimization"
    work.mkdir(parents=True)
    source = work.parent / "system.prmtop"
    source.write_text("topology")
    original = [
        "/engine/pmemd.cuda_SPFP",
        "-O",
        "-p",
        str(source),
        "-o",
        str(work / "min.out"),
    ]
    actual = relative_amber_argv(original, work)
    assert actual == [
        "/engine/pmemd.cuda_SPFP",
        "-O",
        "-p",
        "../system.prmtop",
        "-o",
        "min.out",
    ]
    assert (work / actual[3]).resolve().samefile(source)
    assert all(len(x.encode()) < 256 for x in actual[2:])
    assert original[3] == str(source)
    assert relative_amber_argv(["tleap", "-f", str(source)], work) == [
        "tleap",
        "-f",
        str(source),
    ]
    with pytest.raises(ValueError):
        relative_amber_argv(["sander", "-i"], work)
    with pytest.raises(ValueError):
        relative_amber_argv(["sander", "-i", "/" + "a/" * 160], work)


def test_stage_preserves_bytes_and_refuses_overwrite(tmp_path: Path) -> None:
    source = prepared(tmp_path)
    output = tmp_path / "new"
    argv = MOD.stage_links(source, output)
    assert argv[argv.index("-i") + 1] == "min.in"
    assert (output / "min.in").read_bytes() == (
        source / "minimization/min.in"
    ).read_bytes()
    assert (output / "system.prmtop").samefile(source / "system/complex.prmtop")
    assert (output / "system.rst7").samefile(source / "system/complex.rst7")
    with pytest.raises(FileExistsError):
        MOD.stage_links(source, output)


def test_prepared_resume_has_no_topology_rebuild(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    case = tmp_path / "oldcase"
    old = prepared(case)
    old.rename(case / "amber")
    # Match the qualified prepared-case directory contract.
    (case / "amber").rename(case / "temporary")
    (case / "amber").mkdir()
    (case / "temporary").rename(case / "amber/relaxation")
    MOD.write(case / "chemistry_before.json", {"accepted": True})
    (case / "native_gate").mkdir()
    MOD.write(case / "native_gate/native_gate.json", {"accepted": True})
    template = tmp_path / "amber_template.json"
    MOD.write(
        template,
        {
            "relaxation_config": {
                key: str(tmp_path / key)
                for key in ("amberhome", "engine", "mapping", "mol2")
            },
            "legacy_processor": "processor",
        },
    )
    config = {
        "prepared_cases": {"2026112801": str(case)},
        "output": str(tmp_path / "results"),
        "amber_template": str(template),
    }
    monkeypatch.setattr(MOD, "validate_release", lambda config: None)
    monkeypatch.setattr(MOD, "chemical_gate", lambda *args: {"accepted": True})
    engine = ModuleType("nyl12_covalent.design_model_relaxation")
    engine._environment = lambda paths, gpu: {"CUDA_VISIBLE_DEVICES": gpu}
    engine._final_results = lambda text: (-42.0, 0.04)
    calls = []

    def execute(argv: list, cwd: Path, *args: object) -> object:
        calls.append(argv)
        assert argv[argv.index("-p") + 1] == "system.prmtop"
        assert argv[argv.index("-c") + 1] == "system.rst7"
        (cwd / "min.out").write_text("FINAL RESULTS")
        return SimpleNamespace(returncode=0)

    engine._run = execute
    post = ModuleType("nyl12_covalent.design_case_postprocessing")
    post.process_design_case = lambda **kwargs: {
        "snapshots": {
            "before": {"assigned_ab_count": 4},
            "after": {"assigned_ab_count": 4},
        }
    }
    export = ModuleType("nyl12_covalent.design_pa6_mapping")
    export.export_canonical_heavy = lambda *args: None
    monkeypatch.setitem(sys.modules, "nyl12_covalent.design_model_relaxation", engine)
    monkeypatch.setitem(sys.modules, "nyl12_covalent.design_case_postprocessing", post)
    monkeypatch.setitem(sys.modules, "nyl12_covalent.design_pa6_mapping", export)
    import parmed

    endpoint = SimpleNamespace(
        strip=lambda mask: None,
        save=lambda path, **kwargs: Path(path).write_text("stripped endpoint"),
    )
    monkeypatch.setattr(parmed, "load_file", lambda *args, **kwargs: endpoint)
    result = MOD.run_case(config, 2026112801, "0")
    assert result["force_converged"] and result["chemical_after_accepted"]
    assert result["positive_ab_after"] == 4
    assert len(calls) == 1


@pytest.mark.parametrize("failure", [False, True])
def test_terminal_receipts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: bool
) -> None:
    config = {"output": str(tmp_path / "results")}
    path = tmp_path / "config.json"
    MOD.write(path, config)
    monkeypatch.setattr(
        sys, "argv", ["resume", str(path), "--seed", "2026112801", "--gpu", "0"]
    )
    monkeypatch.setattr(MOD, "journal", lambda *args: None)

    def run(*args: object) -> dict:
        if failure:
            raise RuntimeError("engine failure")
        return {"force_converged": True}

    monkeypatch.setattr(MOD, "run_case", run)
    if failure:
        with pytest.raises(RuntimeError):
            MOD.main()
        assert (tmp_path / "results/worker_2026112801_failed.json").exists()
    else:
        MOD.main()
