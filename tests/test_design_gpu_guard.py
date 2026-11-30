"""Qualify the explicit native CUDA route without GPU allocations in tests."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

from nyl12_covalent import design_gpu_guard as guard


def test_device_minor_requires_unique_kernel_uuid(tmp_path: Path) -> None:
    """The stable UUID, rather than enumeration order, determines device ownership."""
    folder = tmp_path / "pci"
    folder.mkdir()
    info = folder / "information"
    info.write_text("GPU UUID: GPU-a\nDevice Minor: 1\n")
    assert guard.device_minor("GPU-a", tmp_path) == 1
    with pytest.raises(ValueError, match="Expected one"):
        guard.device_minor("GPU-b", tmp_path)


@pytest.mark.parametrize(
    "holders,free,accepted", [("123", 100, False), ("", 100, True), ("", 1, False)]
)
def test_probe_uses_kernel_holders_and_real_cuda(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    holders: str,
    free: int,
    accepted: bool,
) -> None:
    """Busy devices never initialize Torch; free devices must allocate and meet memory gate."""
    origin = tmp_path / "torch.py"
    origin.write_text("qualified torch")
    calls = []
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "GPU-a")
    monkeypatch.setattr(guard, "device_minor", lambda *args: 1)
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(
            returncode=0 if holders else 1, stdout=holders, stderr=""
        ),
    )
    torch = SimpleNamespace(
        __file__=str(origin),
        __version__="qualified",
        version=SimpleNamespace(cuda="13.0"),
        cuda=SimpleNamespace(
            device_count=lambda: 1,
            synchronize=lambda: None,
            mem_get_info=lambda n: (free, 100),
        ),
        zeros=lambda *args, **kwargs: (
            calls.append(kwargs) or SimpleNamespace(item=lambda: 0)
        ),
    )
    monkeypatch.setitem(sys.modules, "torch", torch)
    receipt = guard.probe("GPU-a", 10)
    assert receipt["accepted"] is accepted
    assert bool(calls) is (not bool(holders))
    if calls:
        assert (
            receipt["torch_origin_sha256"]
            == hashlib.sha256(origin.read_bytes()).hexdigest()
        )


def test_probe_rejects_environment_and_fuser_failures(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Unverifiable ownership is an explicit failure, never an idle fallback."""
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "wrong")
    with pytest.raises(ValueError, match="matching"):
        guard.probe("GPU-a", 10)
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "GPU-a")
    with pytest.raises(ValueError, match="Positive"):
        guard.probe("GPU-a", 0)
    monkeypatch.setattr(guard, "device_minor", lambda *args: 0)
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(
            returncode=2, stdout="", stderr="permission"
        ),
    )
    with pytest.raises(RuntimeError, match="fuser failed"):
        guard.probe("GPU-a", 10)


@pytest.mark.parametrize("problem", [None, "hash", "host", "busy", "origin", "uuid"])
def test_require_idle_checks_runtime_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, problem: str | None
) -> None:
    """Native guard receipts must match source pins, host, UUID and Torch origin."""
    source = tmp_path / "guard.py"
    source.write_text("qualified")
    spec = dict(
        hostname="host",
        input_sha256={str(source): hashlib.sha256(source.read_bytes()).hexdigest()},
        command=["python", "probe", "{gpu}"],
        torch_origin="/torch.py",
        torch_origin_sha256="digest",
    )
    receipt = dict(
        hostname="host",
        gpu_uuid="GPU-a",
        accepted=True,
        holders=[],
        torch_origin="/torch.py",
        torch_origin_sha256="digest",
    )
    monkeypatch.setattr(guard.socket, "gethostname", lambda: "host")
    if problem == "hash":
        source.write_text("changed")
    elif problem == "host":
        spec["hostname"] = "another"
    elif problem == "busy":
        receipt.update(accepted=False, holders=[1])
    elif problem == "origin":
        receipt["torch_origin"] = "/other.py"
    elif problem == "uuid":
        receipt["gpu_uuid"] = "GPU-b"
    calls = []

    def run(argv: list[str], **kwargs: object) -> SimpleNamespace:
        calls.append(argv)
        return SimpleNamespace(stdout=json.dumps(receipt))

    monkeypatch.setattr(guard.subprocess, "run", run)
    if problem:
        with pytest.raises((ValueError, RuntimeError)):
            guard.require_idle(spec, "GPU-a")
    else:
        assert guard.require_idle(spec, "GPU-a") == receipt
        assert calls == [["python", "probe", "GPU-a"]]


def test_remote_guard_validates_launch_and_remote_host_separately(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Explicit SSH transport checks the local launcher and remote CUDA identity."""
    source = tmp_path / "probe.py"
    source.write_text("qualified")
    spec = dict(
        transport="ssh",
        launch_hostname="violet",
        hostname="azalea",
        input_sha256={str(source): hashlib.sha256(source.read_bytes()).hexdigest()},
        command=["ssh", "azalea", "probe", "{gpu}"],
        torch_origin="/qualified/torch.py",
        torch_origin_sha256="digest",
    )
    receipt = dict(
        hostname="azalea",
        gpu_uuid="GPU-a",
        holders=[],
        accepted=True,
        torch_origin=spec["torch_origin"],
        torch_origin_sha256="digest",
    )
    monkeypatch.setattr(guard.socket, "gethostname", lambda: "violet")
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(stdout=json.dumps(receipt)),
    )
    assert guard.require_idle(spec, "GPU-a") == receipt
    spec["transport"] = "unspecified_tunnel"
    with pytest.raises(ValueError, match="transport"):
        guard.require_idle(spec, "GPU-a")


def test_guard_cli_launches_only_after_accepted_resource_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The recorded guard is written before the exact authorized prediction command."""
    resource = tmp_path / "gpu_guard.json"
    config = dict(
        gpu_runtime={"explicit": True},
        resource_receipt=str(resource),
        command=["/qualified/boltz", "predict"],
        cwd=str(tmp_path),
        environment={"OMP_NUM_THREADS": "2"},
    )
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    monkeypatch.setattr(
        sys, "argv", ["guard", "--gpu", "GPU-a", "--execute-config", str(path)]
    )
    monkeypatch.setattr(guard, "require_idle", lambda *args: {"accepted": True})
    calls = []

    def run(argv: list[str], **kwargs: object) -> None:
        assert resource.exists()
        calls.append((argv, kwargs))

    monkeypatch.setattr(guard.subprocess, "run", run)
    guard.main()
    assert calls[0][0] == config["command"]
    assert calls[0][1]["env"]["CUDA_VISIBLE_DEVICES"] == "GPU-a"
