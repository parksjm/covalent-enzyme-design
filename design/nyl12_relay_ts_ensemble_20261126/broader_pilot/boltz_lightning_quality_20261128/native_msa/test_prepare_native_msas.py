"""Focused provider orchestration checks without network or GPU access."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

SPEC = importlib.util.spec_from_file_location(
    "native_msa_prepare", Path(__file__).with_name("prepare_native_msas.py")
)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def request_fixture(tmp_path: Path) -> dict[str, Any]:
    """Build a complete mature-chain request with isolated source inputs."""
    request = json.loads(Path(__file__).with_name("local_request.json").read_text())
    for name, row in request["inputs"].items():
        path = tmp_path / f"{name}.yaml"
        path.write_bytes(Path(row["path"]).read_bytes())
        row["path"] = str(path)
    request["output_directory"] = str(tmp_path / "output")
    request["prediction_inputs_directory"] = str(tmp_path / "accepted")
    package = tmp_path / "boltz"
    package.mkdir()
    (package / "__init__.py").write_text("")
    request["expected_module_sha256"] = {
        "__init__.py": MODULE.digest(package / "__init__.py")
    }
    return request


@pytest.mark.parametrize("provider", ["server", "local"])
def test_prepare_native_provider(
    tmp_path: Path, monkeypatch: Any, provider: str
) -> None:
    """Check exact native forwarding, independent caches and accepted input reuse."""
    request = request_fixture(tmp_path)
    request["provider"] = provider
    if provider == "server":
        request["settings"] = {
            "server_url": "https://api.colabfold.com",
            "msa_pairing_strategy": "greedy",
        }
    else:
        database = tmp_path / "db"
        database.mkdir()
        for name in request["db_release"]:
            (database / name).write_text("database identity")
            stat = (database / name).stat()
            request["expected_database_identity"][name] = {
                "bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
        binary = tmp_path / "mmseqs"
        binary.write_text("binary identity")
        request["settings"]["mmseqs_db_dir"] = str(database)
        request["settings"]["mmseqs_binary"] = str(binary)
        request["expected_mmseqs_binary_sha256"] = MODULE.digest(binary)
    path = tmp_path / "request.json"
    path.write_text(json.dumps(request))
    calls: list[dict[str, Any]] = []

    def native(**kwargs: Any) -> None:
        calls.append(kwargs)
        targets = (
            kwargs["targets"] if provider == "local" else {"target": kwargs["data"]}
        )
        for data in targets.values():
            for key, sequence in data.items():
                homolog = ("V" if sequence[0] != "V" else "A") + sequence[1:]
                (kwargs["msa_dir"] / f"{key}.csv").write_text(
                    f"key,sequence\n0,{sequence}\n1,{homolog}\n"
                )

    package = SimpleNamespace(__file__=str(tmp_path / "boltz/__init__.py"))
    backend = SimpleNamespace(
        compute_msa=native,
        compute_msa_colabfold_local_batched=native,
        get_timing_log=lambda: [{"native": "retained"}],
    )
    monkeypatch.setattr(
        MODULE.importlib,
        "import_module",
        lambda name: package if name == "boltz" else backend,
    )
    monkeypatch.setattr(MODULE, "journal", lambda *args: None)
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "allocated-test-gpu")
    MODULE.prepare(path)
    ready = json.loads((tmp_path / "output/ready.json").read_text())
    assert ready["status"] == "ready"
    assert len(ready["inputs"]) == 3
    assert len(calls) == (1 if provider == "local" else 3)
    for name, input_path in ready["inputs"].items():
        document = json.loads(Path(input_path).read_text())
        original = json.loads(Path(request["inputs"][name]["path"]).read_text())
        for entity in document["sequences"][:2]:
            assert Path(entity["protein"].pop("msa")).is_file()
        assert document == original
        assert ready["targets"][name]["shared_native_pair_keys"] == [0, 1]
    with pytest.raises(FileExistsError):
        MODULE.prepare(path)


@pytest.mark.parametrize(
    "case", ["hash", "source", "length", "order", "chemistry", "extra"]
)
def test_request_rejects_changes(tmp_path: Path, case: str) -> None:
    """Reject stale cache identities and unintended molecular input changes."""
    request = request_fixture(tmp_path)
    if case == "source":
        request["expected_module_sha256"] = {}
    elif case == "hash":
        request["inputs"]["WT"]["sha256"] = "incorrect"
    elif case == "length":
        request["targets"]["WT"]["WT_0"] = "A"
    elif case == "order":
        request["targets"]["WT"] = dict(
            reversed(list(request["targets"]["WT"].items()))
        )
    else:
        artifact = request["inputs"]["WT"]
        path = Path(artifact["path"])
        document = json.loads(path.read_text())
        if case == "extra":
            document["templates"] = []
        else:
            document["sequences"][2]["ligand"]["smiles"] = "C"
        path.write_text(json.dumps(document))
        artifact["sha256"] = MODULE.digest(path)
    with pytest.raises(ValueError):
        MODULE.validate_request(request)


@pytest.mark.parametrize(
    "content",
    [
        "key,sequence\n-1,AAA",
        "key,sequence\n0,ABC\n1,ABC",
        "key,sequence\n0,AAA\n1,AA",
        "key,sequence\n0,AAA\n1,AA? ",
        "key,sequence\n0,AAA\n0,AVA",
    ],
)
def test_csv_rejects_invalid_native_outputs(tmp_path: Path, content: str) -> None:
    """Query-only, wrong-query, bad-length/alphabet and duplicate pairs fail."""
    path = tmp_path / "msa.csv"
    path.write_text(content)
    with pytest.raises(ValueError):
        MODULE.audit_csv(path, "AAA")


def test_waiter_binds_genuine_runtime_sources(tmp_path: Path, monkeypatch: Any) -> None:
    """Wait for accepted runtime, pin its sources, then invoke native preparation."""
    spec = importlib.util.spec_from_file_location(
        "native_msa_waiter", Path(__file__).with_name("start_server_when_ready.py")
    )
    assert spec is not None and spec.loader is not None
    waiter = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(waiter)
    directory = tmp_path / "native_msa"
    directory.mkdir()
    monkeypatch.setattr(
        waiter, "__file__", str(directory / "start_server_when_ready.py")
    )
    runtime = tmp_path / "software/upstream/runtime_ready.json"
    runtime.parent.mkdir(parents=True)
    package = tmp_path / "upstream_package"
    for name in ["main.py", "data/msa/mmseqs2.py", "data/const.py"]:
        path = package / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("native source identity")
    request = directory / "server_request.json"
    request.write_text(json.dumps({"expected_module_sha256": {}}))
    monkeypatch.setattr(
        waiter.time, "sleep", lambda _: runtime.write_text('{"status":"ready"}')
    )
    calls: list[list[str]] = []

    def run(command: list[str], **kwargs: Any) -> Any:
        assert kwargs["check"]
        calls.append(command)
        return SimpleNamespace(stdout=str(package))

    monkeypatch.setattr(waiter.subprocess, "run", run)
    waiter.main()
    bound = json.loads(request.read_text())
    assert len(bound["expected_module_sha256"]) == 3
    assert bound["upstream_runtime_gate_sha256"] == MODULE.digest(runtime)
    assert len(calls) == 2
    assert calls[1][-2:] == ["--request", str(request)]
    assert (
        json.loads((directory / "server_waiter_state.json").read_text())["status"]
        == "complete"
    )
    assert len(list((directory / "source_snapshot/server").rglob("*.py"))) == 3
