"""Bounded command and scientific release gate checks."""

import importlib.util
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "steering_native", Path(__file__).with_name("stability_native.py")
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def source() -> dict:
    return {
        "candidate": "WT",
        "seed": 2026112801,
        "command": [
            "/bin/boltz",
            "predict",
            "old.yaml",
            "--seed",
            "2026112801",
            "--out_dir",
            "old",
        ],
    }


def row(seed: int) -> dict:
    return {
        "candidate": "WT",
        "seed": seed,
        "heavy_pairs_lt_1A": 0,
        "protein_chain_count": 8,
        "protein_graph_connected": True,
        "native_identity_accepted": True,
        "force_converged": True,
        "positive_ab_after": 1,
    }


def test_only_one_scientific_flag() -> None:
    original = source()
    result = MOD.command(original, Path("new.yaml"), Path("out"), 1.0)
    assert result == [
        "/bin/boltz",
        "predict",
        "new.yaml",
        "--seed",
        "2026112801",
        "--out_dir",
        "out",
        "--use_potentials",
        "--step_scale",
        "1.0",
    ]
    assert original["command"][2] == "old.yaml"


@pytest.mark.parametrize(
    "change", ["seed", "candidate", "potentials", "override", "mismatch"]
)
def test_command_rejects_expansion(change: str) -> None:
    value = source()
    if change == "seed":
        value["seed"] = 3
    if change == "candidate":
        value["candidate"] = "design"
    if change == "potentials":
        value["command"].append("--use_potentials")
    if change == "override":
        value["command"].append("--override")
    if change == "mismatch":
        value["command"][4] = "9"
    with pytest.raises(ValueError):
        MOD.command(value, Path("x"), Path("y"), 1.0)


@pytest.mark.parametrize(
    "key,value",
    [
        ("heavy_pairs_lt_1A", 1),
        ("protein_chain_count", 7),
        ("protein_graph_connected", False),
        ("native_identity_accepted", False),
        ("force_converged", False),
        ("candidate", "design"),
    ],
)
def test_each_physical_gate_is_required(key: str, value: object) -> None:
    rows = [row(seed) for seed in MOD.SEEDS]
    assert MOD.followup_gate(rows)
    rows[0][key] = value
    assert not MOD.followup_gate(rows)


def test_positive_site_and_exact_pair_required() -> None:
    rows = [row(seed) for seed in MOD.SEEDS]
    for item in rows:
        item["positive_ab_after"] = 0
    assert not MOD.followup_gate(rows)
    with pytest.raises(ValueError):
        MOD.followup_gate(rows[:1])
    rows[1]["seed"] = rows[0]["seed"]
    with pytest.raises(ValueError):
        MOD.followup_gate(rows)


def staged(tmp_path: Path) -> Path:
    """Build a small complete processed-cache case for runtime checks."""

    source_dir = tmp_path / "source"
    source_dir.mkdir()
    yaml = source_dir / "WT_seed_2026112801.yaml"
    yaml.write_text("scientific input\n")
    executable = source_dir / "boltz"
    executable.write_text("qualified executable")
    checkpoint = source_dir / "model.ckpt"
    checkpoint.write_text("weights")
    prior = source_dir / "runs"
    for name in ("processed", "msa"):
        cache = prior / "boltz_results_WT_seed_2026112801" / name
        cache.mkdir(parents=True)
        (cache / "tensor").write_text(name)
    record = source()
    record["case"] = "WT_seed_2026112801"
    record["command"][0] = str(executable)
    record["command"] += ["--checkpoint", str(checkpoint)]
    record["input_sha256"] = {str(yaml): MOD.digest(yaml)}
    record["engine_executable_sha256"] = MOD.digest(executable)
    record["checkpoint_sha256"] = MOD.digest(checkpoint)
    MOD.write(source_dir / "native_prediction.json", record)
    MOD.write(
        source_dir / "case.json", {"input": str(yaml), "remote_output": str(prior)}
    )
    work = tmp_path / "staged"
    MOD.stage(source_dir, work, 1.0)
    return work


def test_stage_bytes_and_runtime_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    work = staged(tmp_path)
    monkeypatch.setenv("NYL12_PROJECT_ROOT", str(tmp_path))
    calls = []

    def fake_run(argv: list, **kwargs: object) -> object:
        from types import SimpleNamespace

        calls.append(argv)
        if argv[0] == "nice":
            plan = __import__("json").loads((work / "control_plan.json").read_text())
            name = Path(plan["command"][2]).stem
            out = Path(plan["command"][plan["command"].index("--out_dir") + 1])
            cif = (
                out
                / f"boltz_results_{name}"
                / "predictions"
                / name
                / f"{name}_model_0.cif"
            )
            cif.parent.mkdir(parents=True)
            cif.write_text("coordinates")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(MOD.subprocess, "run", fake_run)
    MOD.run(work, "1")
    result = __import__("json").loads((work / "native_prediction.json").read_text())
    assert result["status"] == "native_prediction_completed"
    assert result["environment_overrides"]["OMP_NUM_THREADS"] == "1"
    assert calls[1][:3] == ["nice", "-n", "10"]
    with pytest.raises(FileExistsError):
        MOD.run(work, "1")


@pytest.mark.parametrize("kind", ["input", "checkpoint"])
def test_changed_pins_fail_before_launch(tmp_path: Path, kind: str) -> None:
    work = staged(tmp_path)
    plan = __import__("json").loads((work / "control_plan.json").read_text())
    target = (
        Path(plan["command"][2]) if kind == "input" else tmp_path / "source/model.ckpt"
    )
    target.write_text("changed")
    with pytest.raises(ValueError):
        MOD.run(work, "0")


@pytest.mark.parametrize("value", [0.5, 1, 1.5, 2.0, None])
def test_rejects_undeclared_diffusion_protocol(value: object) -> None:
    with pytest.raises(ValueError):
        MOD.command(source(), Path("input"), Path("output"), value)


def test_stage_cannot_overwrite_old_or_reuse_wrong_scale(tmp_path: Path) -> None:
    work = staged(tmp_path)
    with pytest.raises(FileExistsError):
        MOD.stage(tmp_path / "source", work, 1.0)
    import json

    plan = json.loads((work / "control_plan.json").read_text())
    plan["command"][plan["command"].index("--step_scale") + 1] = "1.5"
    MOD.write(work / "control_plan.json", plan)
    with pytest.raises(ValueError):
        MOD.run(work, "0")
