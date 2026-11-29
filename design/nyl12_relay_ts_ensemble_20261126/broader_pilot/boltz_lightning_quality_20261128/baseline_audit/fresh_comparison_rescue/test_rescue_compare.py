"""Object-array archives are hashed without deserialization or inference."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

SPEC = importlib.util.spec_from_file_location(
    "rescue", Path(__file__).with_name("rescue_compare.py")
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def test_object_payload_and_hash_scope(tmp_path: Path) -> None:
    path = tmp_path / "object.npz"
    np.savez(path, objects=np.asarray([{"test": 1}], dtype=object), coords=np.arange(3))
    result = MOD.payloads(path, tmp_path, MOD.digest(path))
    assert set(result) == {"objects.npy", "coords.npy"}
    assert result["objects.npy"]["uncompressed_bytes"] > 0
    with pytest.raises(ValueError):
        MOD.payloads(path, tmp_path, "wronghash")
    with pytest.raises(ValueError):
        MOD.payloads(path, tmp_path / "other", MOD.digest(path))


def test_full_compare_preserves_failed_jobs(tmp_path: Path) -> None:
    source, fresh = tmp_path / "source", tmp_path / "fresh"
    for base in (source, fresh):
        p = base / "boltz_results_case/processed/structures"
        p.mkdir(parents=True)
        np.savez(p / "case.npz", objects=np.asarray([{"stable": True}], dtype=object))
    old = tmp_path / "old.json"
    old.write_text(
        json.dumps(
            {
                "candidate": "07",
                "seed": 123,
                "command": ["boltz", "predict", "case.yaml", "--out_dir", str(source)],
            }
        )
    )
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            {"root": str(tmp_path), "source_receipt": str(old), "output": str(fresh)}
        )
    )
    process = tmp_path / "process_receipt.json"
    process.write_text('{"exit_status": 0}')
    (tmp_path / "chemical_QC.json").write_text('{"accepted": false}')
    expected = process.read_bytes()
    result = MOD.compare(
        config, tmp_path / "new/report.json", lambda *args: {"msa": {"sha256": "same"}}
    )
    assert result["chemical_QC_accepted"] is False
    assert result["prediction_exit_status"] == 0
    assert result["actual_features"]["msa"]["equal"]
    assert result["processed_NPZ_serialized_members"]["case.npz"]["objects.npy"][
        "serialized_payload_equal"
    ]
    assert process.read_bytes() == expected
    with pytest.raises(FileExistsError):
        MOD.compare(config, tmp_path / "new/report.json", lambda *args: {})


def test_cli_uses_pinned_extractor(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import runpy
    import sys

    source, fresh = tmp_path / "source", tmp_path / "fresh"
    for base in (source, fresh):
        p = base / "boltz_results_case/processed/structures"
        p.mkdir(parents=True)
        np.savez(p / "case.npz", object_field=np.asarray([None], dtype=object))
    old = tmp_path / "old.json"
    old.write_text(
        json.dumps(
            {
                "candidate": "WT",
                "seed": 123,
                "command": ["boltz", "predict", "case.yaml", "--out_dir", str(source)],
            }
        )
    )
    extractor = tmp_path / "extractor.py"
    extractor.write_text(
        'def feature_hashes(target, seed):\n    return {"seed": {"sha256": str(seed)}}\n'
    )
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            {
                "root": str(tmp_path),
                "source_receipt": str(old),
                "output": str(fresh),
                "comparison_script": str(extractor),
                "input_sha256": {str(extractor): MOD.digest(extractor)},
            }
        )
    )
    (tmp_path / "process_receipt.json").write_text('{"exit_status": 0}')
    (tmp_path / "chemical_QC.json").write_text('{"accepted": true}')
    output = tmp_path / "rescue.json"
    monkeypatch.setattr(sys, "argv", ["rescue", str(config), str(output)])
    runpy.run_path(
        str(Path(__file__).with_name("rescue_compare.py")), run_name="__main__"
    )
    assert json.loads(output.read_text())["chemical_QC_accepted"]
    extractor.write_text("changed extractor")
    with pytest.raises(ValueError):
        runpy.run_path(
            str(Path(__file__).with_name("rescue_compare.py")), run_name="__main__"
        )
