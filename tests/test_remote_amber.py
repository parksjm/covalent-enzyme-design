"""Verify prepared-only SSH transport and native lifecycle without a GPU launch."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
from typing import Any

import pytest

from nyl12_covalent import remote_amber_driver as driver
from nyl12_covalent import remote_amber_transport as transport


def native_config(tmp_path: Path) -> tuple[dict[str, Any], Path]:
    """Create a synthetic native executable and hashed input tree."""
    work = tmp_path / "minimization"
    work.mkdir()
    engine = tmp_path / "synthetic_engine"
    engine.write_text("#!/bin/sh\nprintf native > min.out\nprintf restart > min.rst7\n")
    engine.chmod(0o700)
    source = work / "min.in"
    source.write_text("synthetic input")
    config = dict(
        hostname="azalea",
        base=str(tmp_path),
        engine=str(engine),
        engine_sha256=driver.digest(engine),
        argv=[str(engine)],
        gpu_uuid="GPU-synthetic",
        environment={},
        timeout_seconds=10,
        input_sha256={str(source): driver.digest(source)},
    )
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    return config, path


def test_native_success(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A real harmless subprocess produces retained exit and output hashes."""
    config, path = native_config(tmp_path)
    monkeypatch.setattr(driver.socket, "gethostname", lambda: "azalea")
    result = driver.execute(config, path)
    assert result["returncode"] == 0
    assert result["engine_sha256"] == driver.digest(Path(config["engine"]))
    assert result["output_sha256"]["min.rst7"] == driver.digest(
        tmp_path / "minimization/min.rst7"
    )
    assert json.loads((tmp_path / "status.json").read_text())["status"] == "completed"


@pytest.mark.parametrize("change", ["host", "input", "engine", "gpu", "longpath"])
def test_native_rejects_changed_identity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    change: str,
) -> None:
    """Wrong host, inputs, executable or argv cannot reach execution."""
    config, path = native_config(tmp_path)
    monkeypatch.setattr(
        driver.socket, "gethostname", lambda: "other" if change == "host" else "azalea"
    )
    if change == "input":
        (tmp_path / "minimization/min.in").write_text("changed")
    elif change == "engine":
        config["engine_sha256"] = "wrong"
    elif change == "gpu":
        config["gpu_uuid"] = "0"
    elif change == "longpath":
        config["argv"].append("x" * 256)
    with pytest.raises(ValueError):
        driver.execute(config, path)


def test_native_timeout_only_owns_child(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Timeout terminates only the newly created synthetic process group."""
    config, path = native_config(tmp_path)
    engine = Path("/bin/sleep")
    config.update(
        engine=str(engine),
        engine_sha256=driver.digest(engine),
        argv=[str(engine), "2"],
        timeout_seconds=0.01,
    )
    monkeypatch.setattr(driver.socket, "gethostname", lambda: "azalea")
    result = driver.execute(config, path)
    assert result["returncode"] == 124 and result["status"] == "failed"


@pytest.mark.parametrize("corrupt", [False, True])
def test_returned_outputs_and_relative_arguments(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    corrupt: bool,
) -> None:
    """The real transport manifest binds identical inputs and returned outputs."""
    base = tmp_path / "local"
    work = base / "minimization"
    (base / "system").mkdir(parents=True)
    work.mkdir()
    for name in ("complex.prmtop", "complex.rst7"):
        (base / "system" / name).write_text(name)
    (work / "min.in").write_text("mdin")
    source = tmp_path / "driver.py"
    source.write_text("frozen source")
    spec = dict(
        host="azalea",
        key="/key",
        base="/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/test_remote/case",
        driver=str(source),
        driver_sha256=transport.digest(source),
        engine="/remote/pmemd.cuda_SPFP",
        engine_sha256="qualified",
        gpu_uuid="GPU-synthetic",
        environment={},
        timeout_seconds=5,
        session="synthetic_session",
        python="/remote/python",
    )
    outputs = {"min.out": b"native", "min.rst7": b"restart"}
    state = {
        "returncode": 0,
        "output_sha256": {
            name: transport.hashlib.sha256(data).hexdigest()
            for name, data in outputs.items()
        },
    }

    def remote(
        unused: dict, args: list[str], *, check: bool = True
    ) -> subprocess.CompletedProcess[str]:
        del unused, check
        if args[:2] == ["test", "-e"]:
            return subprocess.CompletedProcess(args, 1, "")
        if args[0] == "cat":
            return subprocess.CompletedProcess(args, 0, json.dumps(state))
        return subprocess.CompletedProcess(args, 0, "")

    def copy(unused: dict, source: str, destination: str) -> None:
        del unused, destination
        if source.startswith("azalea:"):
            for name, data in outputs.items():
                (work / name).write_bytes(data + (b"bad" if corrupt else b""))

    monkeypatch.setattr(transport, "ssh", remote)
    monkeypatch.setattr(transport, "copy", copy)
    argv = [
        "/local/pmemd.cuda_SPFP",
        "-i",
        str(work / "min.in"),
        "-p",
        str(base / "system/complex.prmtop"),
    ]
    events: list[dict[str, Any]] = []
    if corrupt:
        with pytest.raises(ValueError, match="changed"):
            transport.run_remote(
                spec,
                argv,
                work,
                work / "transport.log",
                base / "commands.jsonl",
                events,
            )
    else:
        result = transport.run_remote(
            spec, argv, work, work / "transport.log", base / "commands.jsonl", events
        )
        assert result.returncode == 0
        assert result.args == [
            "/remote/pmemd.cuda_SPFP",
            "-i",
            "min.in",
            "-p",
            "../system/complex.prmtop",
        ]
        assert events[0]["host"] == "azalea"


def test_adapter_pin_is_required(tmp_path: Path) -> None:
    """A changed prepared adapter cannot execute."""
    source = tmp_path / "prepared.py"
    source.write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        transport.minimize_prepared(
            tmp_path,
            dict(
                prepared_adapter=str(source),
                prepared_adapter_sha256="old",
                gpu="GPU-synthetic",
                remote_amber={"gpu_uuid": "GPU-synthetic"},
            ),
        )


def test_wrong_remote_host_is_rejected() -> None:
    """The transport cannot target an unapproved workstation."""
    with pytest.raises(ValueError, match="Azalea"):
        transport.ssh(dict(host="other"), ["true"])


@pytest.mark.parametrize("invalid", [False, True])
def test_driver_cli_publishes_native_or_input_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    invalid: bool,
) -> None:
    """CLI input failures become terminal receipts instead of infinite waits."""
    config, path = native_config(tmp_path)
    if invalid:
        config["engine_sha256"] = "changed"
        path.write_text(json.dumps(config))
    monkeypatch.setattr(driver.socket, "gethostname", lambda: "azalea")
    monkeypatch.setattr("sys.argv", ["driver", "--config", str(path)])
    if invalid:
        with pytest.raises(ValueError):
            driver.main()
    else:
        with pytest.raises(SystemExit) as caught:
            driver.main()
        assert caught.value.code == 0
    receipt = json.loads((tmp_path / "status.json").read_text())
    assert receipt["returncode"] == (125 if invalid else 0)


def test_prepared_adapter_reuses_and_restores_qualified_runner(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only transport is replaced; original minimizer and state are preserved."""
    source = tmp_path / "prepared.py"
    source.write_text("""from types import SimpleNamespace
qualified = SimpleNamespace(_run="original_runner")
def minimize_prepared(output, config):
    work = output / "minimization"
    work.mkdir()
    result = qualified._run([], work, {}, work / "log", output / "commands", [], [])
    assert result.returncode == 0
    return {"force_converged": True}
""")
    created = []
    factory = transport.importlib.util.module_from_spec

    def track(spec: Any) -> Any:
        module = factory(spec)
        created.append(module)
        return module

    def native(
        spec: dict, argv: list, work: Path, *args: object
    ) -> subprocess.CompletedProcess:
        del spec, argv, args
        (work / "remote_execution.json").write_text(json.dumps({"hostname": "azalea"}))
        return subprocess.CompletedProcess([], 0)

    monkeypatch.setattr(transport.importlib.util, "module_from_spec", track)
    monkeypatch.setattr(transport, "run_remote", native)
    config = dict(
        prepared_adapter=str(source),
        prepared_adapter_sha256=transport.digest(source),
        gpu="GPU-synthetic",
        remote_amber={"gpu_uuid": "GPU-synthetic"},
    )
    result = transport.minimize_prepared(tmp_path, config)
    assert result["force_converged"] is True
    assert result["remote_execution"]["hostname"] == "azalea"
    assert created[0].qualified._run == "original_runner"


def test_scheduled_gpu_mismatch_rejected(tmp_path: Path) -> None:
    """Resource scheduling and actual remote execution must use the same UUID."""
    with pytest.raises(ValueError, match="Scheduled GPU"):
        transport.minimize_prepared(
            tmp_path, {"gpu": "GPU-one", "remote_amber": {"gpu_uuid": "GPU-two"}}
        )


def test_absolute_deadline_rejects_engine_start(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Time spent copying inputs cannot extend the independent remote engine."""
    config, path = native_config(tmp_path)
    config["finish_deadline_unix"] = 99
    monkeypatch.setattr(driver.socket, "gethostname", lambda: "azalea")
    monkeypatch.setattr(driver.time, "time", lambda: 100)
    result = driver.execute(config, path)
    assert result["returncode"] == 124
    assert result["status"] == "budget_expired_before_engine"
    assert not (tmp_path / "minimization/min.out").exists()
