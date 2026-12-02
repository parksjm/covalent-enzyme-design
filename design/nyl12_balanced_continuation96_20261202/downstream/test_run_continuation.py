"""Exercise finite source05 dispatch, resource ordering and scientific hold gates."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
import sys
from typing import Any

import pytest

SPEC = importlib.util.spec_from_file_location(
    "continue96", Path(__file__).with_name("run_continuation.py")
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def receipt() -> dict[str, Any]:
    return dict(
        force_converged=True,
        chemical_after_accepted=True,
        endpoint_assembly_accepted=True,
        postprocess=dict(
            snapshots=dict(after=dict(target_phi_sign=1, all_amide_site_rows=[{}] * 48))
        ),
    )


@pytest.mark.parametrize("bad", ["none", "count", "force", "phi", "amides"])
def test_canary_strict(bad: str) -> None:
    report = dict(status="completed", Amber=[dict(receipt="r")] * 8)
    gate = receipt()
    if bad == "count":
        report["Amber"] = []
    if bad == "force":
        gate["force_converged"] = False
    if bad == "phi":
        gate["postprocess"]["snapshots"]["after"]["target_phi_sign"] = -1
    if bad == "amides":
        gate["postprocess"]["snapshots"]["after"]["all_amide_site_rows"] = []
    if bad == "none":
        assert MODULE.qualify_canary(report, lambda _: gate)["accepted"]
    else:
        with pytest.raises(ValueError):
            MODULE.qualify_canary(report, lambda _: gate)


def test_budget_and_atomic_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(MODULE, "HERE", tmp_path)
    MODULE.state("queued")
    assert (
        json.loads((tmp_path / "native_state.json").read_text())["status"] == "queued"
    )
    monkeypatch.setattr(MODULE.time, "time", lambda: 10000)
    with pytest.raises(TimeoutError):
        MODULE.budget(11000)
    MODULE.budget(20000)


def test_native_control_rehearsal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    here = tmp_path / "new/downstream"
    here.mkdir(parents=True)
    campaign = here.parent
    (campaign / "upstream").mkdir()
    cohort_path = campaign / "upstream/cohort_all.json"
    cohort_path.write_text("{}")
    monkeypatch.setattr(MODULE, "HERE", here)
    monkeypatch.setattr(MODULE, "CAMPAIGN", campaign)
    calls = []
    cases = [
        dict(candidate=c)
        for c in (
            "WT",
            "WT",
            "continued_001",
            "continued_001",
            "continued_002",
            "continued_002",
            "continued_003",
            "continued_003",
        )
    ] + [dict(candidate="bulk")] * 186
    cohort = dict(cases=cases, overall_cutoff="2030-01-01T00:00:00+00:00")

    def read(path: Path) -> dict[str, Any]:
        if path.name == "pipeline_plan01.json":
            return dict(deadline="2030-01-01T00:00:00+00:00")
        if path.name == "source_manifest01.json":
            return dict(source_sha256={})
        if path.name == "cohort_all.json":
            return cohort
        return {}

    monkeypatch.setattr(MODULE, "read", read)
    control = SimpleNamespace(
        journal=lambda *a: calls.append(("journal", a)),
        write=lambda p, v: calls.append(("write", p.name)),
        run=lambda *a: (
            calls.append(("run", a[1]))
            or dict(status="completed", Amber=[dict(receipt="r")] * 8)
        ),
    )
    overlay = SimpleNamespace(
        install=lambda: calls.append(("install",)), load=lambda *a: control
    )
    monkeypatch.setattr(
        MODULE.importlib.util,
        "spec_from_file_location",
        lambda *a: SimpleNamespace(loader=SimpleNamespace(exec_module=lambda _: None)),
    )
    monkeypatch.setattr(MODULE.importlib.util, "module_from_spec", lambda _: overlay)
    drains = iter([False, True])
    guards = iter([False, True])

    def drain(*args: Any) -> dict[str, Any]:
        ready = next(drains)
        calls.append(("drain", ready))
        return dict(
            ready_for_GPU_guard=ready,
            outstanding_process_status=[],
            controller_status="completed" if ready else "waiting",
        )

    def guard(*args: Any) -> list[dict[str, Any]]:
        if not next(guards):
            raise RuntimeError("busy")
        calls.append(("guard",))
        return [dict(accepted=True)]

    monkeypatch.setitem(
        sys.modules,
        "nyl12_covalent.design_queue_drain",
        SimpleNamespace(drain_snapshot=drain, require_idle_gpus=guard),
    )
    monkeypatch.setattr(MODULE.time, "sleep", lambda _: None)
    monkeypatch.setattr(MODULE, "qualify_canary", lambda report: dict(accepted=True))
    MODULE.main()
    assert [c for c in calls if c[0] == "run"] == [
        ("run", "canary01"),
        ("run", "release01"),
    ]
    assert (
        calls.index(("drain", True))
        < calls.index(("guard",))
        < calls.index(("run", "canary01"))
    )
    assert json.loads((here / "native_state.json").read_text())["status"] == "completed"
