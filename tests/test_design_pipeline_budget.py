"""Verify finite cutoffs preserve live evidence and still publish reports."""

from pathlib import Path

from nyl12_covalent.design_pipeline_budget import close_budget, budget_report_status
from nyl12_covalent.design_pipeline_manifest import write_terminal_case_manifest


def test_cutoff_preserves_running_and_accepted_evidence(tmp_path: Path) -> None:
    plan = {"cases": [{"case_id": "WT"}]}
    accepted = {"status": "completed", "receipt_sha256": "unchanged"}
    state = {
        "cases": {
            "WT": {
                "native_qc": accepted,
                "amber": {"status": "submitted"},
                "ipsae2": {"status": "pending_resource"},
            }
        }
    }
    close_budget(plan, state)
    stages = state["cases"]["WT"]
    assert stages["native_qc"] is accepted
    assert stages["amber"]["status"] == "submitted"
    assert stages["ipsae2"]["reason"] == "cutoff_skipped"
    assert budget_report_status(state) == "finalizing_budget"
    path = tmp_path / "terminal.json"
    write_terminal_case_manifest(plan, state, path)
    import json

    row = json.loads(path.read_text())["cases"][0]
    assert row["execution_states"]["amber"] == "submitted"
    assert row["cutoff_snapshot"] is True
    stages.update(metrics={"status": "completed"}, inspection={"status": "completed"})
    assert budget_report_status(state) == "budget_exhausted"
