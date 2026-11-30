"""Check exact native receipt adaptation and immutable stage CLI boundaries."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

SOURCE = (
    Path(__file__).resolve().parents[1]
    / "design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/six_model_controls_20261129/amber_followthrough_20261129_attempt01/source/amber_followthrough.py"
)


@pytest.fixture
def adapter(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    """Load the fixed six-case wrapper with an isolated filesystem and no journal side effects."""
    spec = importlib.util.spec_from_file_location("six_amber_adapter", SOURCE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    base, campaign = tmp_path / "attempt", tmp_path / "campaign"
    base.mkdir()
    campaign.mkdir()
    monkeypatch.setattr(module, "BASE", base)
    monkeypatch.setattr(module, "CAMPAIGN", campaign)
    monkeypatch.setattr(module, "journal", lambda *args: None)
    monkeypatch.setattr(module, "source_guard", lambda: dict(input_sha256={}))
    return module


def write(path: Path, data: object) -> None:
    """Write one JSON test input."""
    path.write_text(json.dumps(data))


def test_prepare_translates_exact_identity(
    adapter: ModuleType, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Upstream actual_seed becomes the declared matched-case seed without changing sequences."""
    from nyl12_covalent import design_model_relaxation, matched_original_amber

    case = dict(
        identity="WT_seed_7",
        candidate="WT",
        seed=7,
        input=str(adapter.CAMPAIGN / "query.yaml"),
    )
    Path(case["input"]).write_text("immutable input")
    primary = adapter.CAMPAIGN / "primary.json"
    write(primary, dict(ligand_graph_manifest="/declared_graph.json"))
    write(
        adapter.CAMPAIGN / "config.json",
        dict(
            postprediction_references=dict(primary_config=str(primary)),
            candidates=[
                dict(candidate="WT", alpha_sequence="AAAA", beta_sequence="TTTT")
            ],
            cases=[case],
        ),
    )
    protocol = dict(approved_reference_manifest="/approved.json", relaxation_config={})
    write(adapter.BASE / "protocol.json", protocol)
    work = adapter.CAMPAIGN / "execution_attempt02" / case["identity"]
    work.mkdir(parents=True)
    raw = work / "raw.cif"
    raw.write_text("native original")
    write(work / "assessment.json", dict(physically_accepted=True))
    write(
        work / "native_prediction.json",
        dict(prediction_cif=str(raw), exit_status=0, actual_seed=7),
    )

    def canonicalize(actual: dict, plan: dict, out: Path) -> Path:
        receipt = json.loads(Path(actual["native_receipt"]).read_text())
        assert receipt["seed"] == 7
        assert receipt["prediction_cif_sha256"] == adapter.digest(raw)
        assert receipt["target_phi_sign"] == 1
        identity = json.loads(Path(actual["case_input"]).read_text())
        assert identity["sequences"] == dict(alpha="AAAA", beta="TTTT")
        return out / "canonical.pdb"

    monkeypatch.setattr(matched_original_amber, "_canonicalize", canonicalize)
    monkeypatch.setattr(
        matched_original_amber, "severe_clashes", lambda path: dict(accepted=True)
    )
    monkeypatch.setattr(
        design_model_relaxation,
        "relax_model",
        lambda *args, **kwargs: dict(
            dry_topology=dict(formal_solute_charge=-8),
            salt=dict(sodium_count=20, chloride_count=12),
        ),
    )
    adapter.prepare()
    ready = json.loads(
        (adapter.BASE / case["identity"] / "case_ready.json").read_text()
    )
    assert ready["seed"] == 7 and ready["native_accepted"] is True
    assert (adapter.BASE / "prepared_cases.json").exists()
    assert (
        adapter.BASE / case["identity"] / "native_confidence/raw.cif"
    ).read_text() == raw.read_text()


def test_run_case_preserves_process_and_force_distinction(
    adapter: ModuleType, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The fixed native worker publishes failed force acceptance without silently retrying."""
    import sys
    from nyl12_covalent import design_case_postprocessing, matched_original_amber

    name = "WT_seed_7"
    work = adapter.BASE / name
    work.mkdir()
    write(work / "case_ready.json", dict(case=name, native_accepted=True))
    engine = adapter.BASE / "engine"
    engine.write_text("validated engine")
    monkeypatch.setattr(matched_original_amber, "ENGINE", engine)
    monkeypatch.setattr(matched_original_amber, "ENGINE_SHA256", adapter.digest(engine))
    gate = adapter.BASE / "gate.py"
    gate.write_text('def audit(path, output):\n    return {"accepted": True}\n')
    write(adapter.BASE / "release.json", dict(chemical_gate=str(gate)))
    write(
        adapter.BASE / "protocol.json",
        dict(
            legacy_processor="/legacy",
            relaxation_config=dict(mapping="/mapping", mol2="/mol2"),
        ),
    )
    monkeypatch.setattr(
        adapter.subprocess, "run", lambda *args, **kwargs: SimpleNamespace(stdout="")
    )
    calls = []

    def minimize(path: Path, config: dict) -> dict:
        calls.append(config["gpu"])
        return dict(force_converged=False, final_rms_gradient=0.2)

    monkeypatch.setitem(
        sys.modules,
        "prepared_minimization",
        SimpleNamespace(minimize_prepared=minimize),
    )
    monkeypatch.setattr(
        design_case_postprocessing,
        "process_design_case",
        lambda **kwargs: dict(case=kwargs["case"]),
    )
    adapter.run_case(name, "GPU-exact")
    result = json.loads((work / "scientific_acceptance.json").read_text())
    assert calls == ["GPU-exact"]
    assert result["force_converged"] is False
    assert result["chemical_after_accepted"] is True
    assert result["MD_launched"] is False


@pytest.mark.parametrize(
    "arguments", [["prepare"], ["run", "--case", "WT_seed_7", "--gpu", "GPU-exact"]]
)
def test_cli_exact_stage(
    adapter: ModuleType, monkeypatch: pytest.MonkeyPatch, arguments: list[str]
) -> None:
    """Only the explicitly selected stage and case are dispatched."""
    calls = []
    monkeypatch.setattr("sys.argv", [str(SOURCE), *arguments])
    monkeypatch.setattr(adapter, "prepare", lambda: calls.append("prepare"))
    monkeypatch.setattr(
        adapter, "run_case", lambda name, gpu: calls.append((name, gpu))
    )
    adapter.main()
    assert calls == (
        ["prepare"] if arguments == ["prepare"] else [("WT_seed_7", "GPU-exact")]
    )
