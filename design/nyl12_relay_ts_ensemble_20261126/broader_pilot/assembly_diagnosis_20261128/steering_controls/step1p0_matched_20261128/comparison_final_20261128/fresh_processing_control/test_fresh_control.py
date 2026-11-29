"""Bound exact-command, empty-output, process/QC separation and comparison checks."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

SPEC = importlib.util.spec_from_file_location(
    "fresh", Path(__file__).with_name("fresh_control.py")
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def test_only_outdir_changes_and_nonempty_rejected(tmp_path: Path) -> None:
    argv = [
        "boltz",
        "predict",
        "exact.yaml",
        "--seed",
        "2026112801",
        "--step_scale",
        "1.0",
        "--out_dir",
        "OLD",
    ]
    output = tmp_path / "new"
    actual = MOD.fresh_command(argv, output)
    assert [i for i, (a, b) in enumerate(zip(argv, actual, strict=True)) if a != b] == [
        8
    ]
    output.mkdir()
    assert MOD.fresh_command(argv, output) == actual
    (output / "processed").mkdir()
    with pytest.raises(FileExistsError):
        MOD.fresh_command(argv, output)
    with pytest.raises(ValueError):
        MOD.fresh_command(["boltz", "predict"], output)


@pytest.mark.parametrize("qc", [True, False])
def test_expected_qc_rejection_is_prediction_success(qc: bool) -> None:
    assert MOD.classify(0, 0 if qc else 2, {"accepted": qc}) == {
        "prediction_completed": True,
        "chemical_QC_accepted": qc,
    }
    assert not MOD.classify(1, None, None)["prediction_completed"]
    with pytest.raises(ValueError):
        MOD.classify(0, 0, {"accepted": False})


@pytest.mark.parametrize("exit_status,qc", [(0, True), (0, False), (1, False)])
def test_complete_runtime_receipts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exit_status: int, qc: bool
) -> None:
    source = tmp_path / "source.json"
    original = {
        "candidate": "WT",
        "seed": 2026112802,
        "command": ["boltz", "predict", "case.yaml", "--out_dir", "OLD"],
    }
    MOD.write(source, original)
    cfg = tmp_path / "config.json"
    config = {
        "source_receipt": str(source),
        "output": str(tmp_path / "runs"),
        "environment": {},
        "project_python": "uvpython",
        "chemical_gate": "gate.py",
        "comparison_script": "compare.py",
        "input_sha256": {str(source): MOD.digest(source)},
    }
    MOD.write(cfg, config)

    def execute(argv: list, **kwargs: object) -> object:
        if argv[0] == "boltz":
            if exit_status == 0:
                cif = (
                    tmp_path
                    / "runs/boltz_results_case/predictions/case/case_model_0.cif"
                )
                cif.parent.mkdir(parents=True)
                cif.write_text("prediction")
            return SimpleNamespace(returncode=exit_status)
        if argv[0] == "uvpython":
            MOD.write(tmp_path / "chemical_QC.json", {"accepted": qc})
            return SimpleNamespace(returncode=0 if qc else 2)
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(MOD.subprocess, "run", execute)
    result = MOD.run(cfg)
    assert result["prediction_completed"] is (exit_status == 0)
    assert (tmp_path / "process_receipt.json").exists()
    assert (tmp_path / "diagnostic_outcome.json").exists()


def test_feature_structure_comparison(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    spec = importlib.util.spec_from_file_location(
        "compare", Path(__file__).with_name("compare_features.py")
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    old, new = tmp_path / "old", tmp_path / "fresh"
    for root in (old, new):
        folder = root / "boltz_results_case/processed/structures"
        folder.mkdir(parents=True)
        np.savez(folder / "case.npz", atom_indices=np.asarray([1, 2, 3]))
    receipt = tmp_path / "receipt.json"
    MOD.write(
        receipt,
        {
            "seed": 2026112801,
            "command": ["boltz", "predict", "case.yaml", "--out_dir", str(old)],
        },
    )
    cfg = tmp_path / "config.json"
    MOD.write(cfg, {"source_receipt": str(receipt), "output": str(new)})
    monkeypatch.setattr(
        module, "feature_hashes", lambda *args: {"msa": {"sha256": "equal"}}
    )
    module.main(cfg)
    report = json.loads((tmp_path / "feature_structure_comparison.json").read_text())
    assert report["feature_tensors"]["msa"]["equal"]
    assert report["processed_structure_arrays"]["case.npz"]["atom_indices"][
        "array_equal"
    ]
