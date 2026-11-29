"""Bound queue scope, native argv, confidence mapping and independent failures."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import campaign_common as common  # noqa: E402
import collect_results as collector  # noqa: E402
import confidence_metrics as metrics  # noqa: E402
import predict_case as predictor  # noqa: E402
import worker as queue  # noqa: E402


def pins(tmp_path: Path) -> dict:
    path = tmp_path / "immutable"
    path.write_text("pinned")
    return {str(path): common.digest(path)}


def confidence() -> dict:
    return {
        **{key: 0.5 for key in metrics.SCALARS},
        "pair_chains_iptm": {
            str(a): {str(b): a * 100 + b for b in range(12)} for a in range(12)
        },
    }


def geometry() -> tuple[list, dict]:
    rows = [
        {
            "site": site,
            "ligand": "IJKL"[index],
            "tier": "A",
            "herschlag_phi": 75.0,
            "d1": float(n + 1),
            "d2": 2.9,
            "d3": 3.0,
            "a_bd": 105.0,
        }
        for index, site in enumerate(metrics.SITES)
        for n in range(12)
    ]
    return rows, {
        "assigned": [rows[index * 12] for index in range(4)],
        "assigned_ab_count": 4,
    }


def test_readiness_pins_gpu_and_environment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    hashed = pins(tmp_path)
    path = tmp_path / "ready.json"
    common.write(path, {"status": "ready", "input_sha256": hashed})
    assert common.ready(path)["status"] == "ready"
    common.verify(hashed)
    with pytest.raises(ValueError):
        common.verify({})
    common.write(path, {"status": "failed"})
    with pytest.raises(RuntimeError):
        common.ready(path)
    with pytest.raises(TimeoutError):
        common.ready(tmp_path / "absent", timeout_hours=0)
    common.write(path, {"status": "failed"})
    with pytest.raises(RuntimeError):
        common.ready(tmp_path / "absent", failure=path)
    (tmp_path / "immutable").write_text("changed")
    with pytest.raises(ValueError):
        common.verify(hashed)
    monkeypatch.setattr(
        common.subprocess, "check_output", lambda *args, **kwargs: "gpu0,123\n"
    )
    with pytest.raises(RuntimeError):
        common.require_idle("gpu0")
    common.require_idle("gpu1")
    env = common.environment({"python": "/qualified/bin/python"}, "gpu1")
    assert env["CUDA_VISIBLE_DEVICES"] == "gpu1" and env["OMP_NUM_THREADS"] == "1"
    assert env["BOLTZ_MMSEQS_DB_DIR"] == "/data/boltz_db"
    monkeypatch.setattr(common.subprocess, "run", lambda *args, **kwargs: None)
    common.journal({"root": str(tmp_path)}, "intent", "test", "test")


@pytest.mark.parametrize("exit_status", [0, 1])
def test_exact_native_command_and_process_census(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exit_status: int
) -> None:
    source = tmp_path / "WT.yaml"
    source.write_text("scientific inputs")
    hashed = pins(tmp_path)
    config = {
        "root": str(tmp_path),
        "output": str(tmp_path / "cases"),
        "input_sha256": hashed,
    }
    runtime = {
        "python": "/runtime/python",
        "executable": "/runtime/boltz",
        "checkpoint": "/weights/model",
        "input_sha256": hashed,
    }
    provider = {"inputs": {"WT": str(source)}, "input_sha256": hashed}
    output = tmp_path / "fresh"
    argv = predictor.command(runtime, source, output, 2026112801, "upstream_server")
    assert argv[argv.index("--step_scale") + 1] == "1.5"
    assert "--write_full_pae" in argv and "--use_msa_server" in argv
    assert "--use_colabfold_search" in predictor.command(
        runtime, source, output, 2026112802, "lightning_local"
    )
    with pytest.raises(ValueError):
        predictor.command(runtime, source, output, 7, "upstream_server")
    output.mkdir()
    with pytest.raises(FileExistsError):
        predictor.command(runtime, source, output, 2026112801, "upstream_server")
    monkeypatch.setattr(predictor, "journal", lambda *args: None)
    monkeypatch.setattr(predictor, "require_idle", lambda *args: None)

    def execute(command: list, **kwargs: object) -> object:
        cli = command[3:]
        folder = (
            Path(cli[cli.index("--out_dir") + 1]) / "boltz_results_WT/predictions/WT"
        )
        folder.mkdir(parents=True)
        for name in [
            "WT_model_0.cif",
            "confidence_WT_model_0.json",
            "plddt_WT_model_0.npz",
            "pae_WT_model_0.npz",
        ]:
            (folder / name).write_text("native artifact")
        return SimpleNamespace(returncode=exit_status)

    monkeypatch.setattr(predictor.subprocess, "run", execute)
    if exit_status:
        with pytest.raises(RuntimeError):
            predictor.run(
                config, runtime, provider, "WT", 2026112801, "upstream_server", "gpu0"
            )
    else:
        result = predictor.run(
            config, runtime, provider, "WT", 2026112801, "upstream_server", "gpu0"
        )
        assert (
            result["prediction_wall_seconds"] >= 0 and len(result["output_sha256"]) == 4
        )
    with pytest.raises(ValueError):
        predictor.run(
            config, runtime, provider, "invented", 2026112801, "upstream_server", "gpu0"
        )


def test_site_confidence_uses_native_permutation_and_qc(tmp_path: Path) -> None:
    atoms = [SimpleNamespace(chain=chain, confidence=80.0) for chain in "ABCDEFGHIJKL"]
    raw = confidence()
    global_scores, chains = metrics.summarize(raw, atoms)
    assert global_scores["ptm"] == 0.5
    all48, signed = geometry()
    indices = {chain: str(i) for i, chain in enumerate("ABCDEFGHIJKL")}
    pairing = dict(zip("ABCD", "HGFE", strict=True))
    accepted = metrics.four_sites(all48, signed, raw, indices, pairing, chains, True)
    assert accepted[0]["native_beta"] == "H"
    assert accepted[0]["iptm_beta_to_ligand"] == 708
    rejected = metrics.four_sites(all48, signed, raw, indices, pairing, chains, False)
    assert all(
        row["gate_assignment"] is None and row["Tier"] == "unassigned"
        for row in rejected
    )
    with pytest.raises(ValueError):
        metrics.summarize(raw, atoms[:8])
    with pytest.raises(ValueError):
        metrics.four_sites([], signed, raw, indices, pairing, chains, True)


@pytest.mark.parametrize("seed", [2026112801, 2026112802])
def test_fixed_worker_keeps_independent_failures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, seed: int
) -> None:
    config = {
        "input_sha256": pins(tmp_path),
        "gpu_by_seed": {str(seed): "gpu"},
        "checkpoint": "/weight",
        "workers": str(tmp_path / "workers"),
        "output": str(tmp_path / "cases"),
        "runtimes": {arm: "runtime_" + arm for arm in predictor.ARMS},
        "providers": {arm: "provider_" + arm for arm in predictor.ARMS},
        "local_process": str(tmp_path / "local.json"),
        "local_producer": "producer.py",
        "local_request": "request.json",
        "local_log": str(tmp_path / "local.log"),
    }
    path = tmp_path / "config.json"
    common.write(path, config)
    monkeypatch.setattr(queue, "journal", lambda *args: None)
    monkeypatch.setattr(queue, "require_idle", lambda *args: None)
    monkeypatch.setattr(
        queue,
        "ready",
        lambda path, **kwargs: {
            "python": "/runtime/python",
            "input_sha256": config["input_sha256"],
        },
    )
    monkeypatch.setattr(
        queue.subprocess, "run", lambda *args, **kwargs: SimpleNamespace(returncode=0)
    )
    calls = []

    def predict(
        config: dict,
        runtime: dict,
        provider: dict,
        candidate: str,
        actual_seed: int,
        arm: str,
        gpu: str,
    ) -> dict:
        calls.append((candidate, arm))
        if candidate == "relay_prot101_03" and arm == "upstream_server":
            raise RuntimeError("independent case failure")
        work = Path(config["output"]) / candidate / f"actual_seed_{actual_seed}" / arm
        work.mkdir(parents=True)
        return {"prediction_wall_seconds": 1.0}

    monkeypatch.setattr(queue, "run", predict)
    monkeypatch.setattr(
        queue,
        "assess",
        lambda *args: {"physically_accepted": True, "positive_phi_AB_assigned": 1},
    )
    result = queue.worker(path, seed)
    assert (
        len(calls) == 6 and result["status"] == "terminal" and result["failures"] == 1
    )
    with pytest.raises(FileExistsError):
        queue.worker(path, seed)
    with pytest.raises(ValueError):
        queue.worker(path, 0)


def test_collector_all_twelve_preserves_partial_confidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = {
        "input_sha256": pins(tmp_path),
        "workers": str(tmp_path / "workers"),
        "comparison": str(tmp_path / "comparison"),
        "output": str(tmp_path / "cases"),
    }
    for seed in predictor.SEEDS:
        cases = {}
        for candidate in predictor.CANDIDATES:
            for arm in predictor.ARMS:
                value = {
                    "candidate": candidate,
                    "actual_seed": seed,
                    "arm": arm,
                    "status": "failed",
                }
                cases[f"{candidate}_{arm}"] = value
                work = Path(config["output"]) / candidate / f"actual_seed_{seed}" / arm
                common.write(
                    work / "confidence_native.json", {"confidence": {"ptm": 0.75}}
                )
        common.write(
            Path(config["workers"]) / f"seed_{seed}.json",
            {"status": "terminal", "cases": cases},
        )
    path = tmp_path / "config.json"
    common.write(path, config)
    monkeypatch.setattr(collector, "journal", lambda *args: None)
    result = collector.collect(path)
    assert result == {
        "models": 12,
        "sites": 48,
        "failures": 12,
        "interpretation": result["interpretation"],
    }
    models = json.loads(
        (Path(config["comparison"]) / "model_comparison.json").read_text()
    )
    assert all(row["ptm"] == 0.75 for row in models)
    with pytest.raises(TimeoutError):
        collector.collect(path, 0)
