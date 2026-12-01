"""Test real receipt routing and acceptance for the recovered six-model canary."""

import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]


def test_actual_plan_routes_original_native_receipts() -> None:
    """Require exact seed and command evidence for every actual scoring callback."""
    plan = json.loads((BASE / "canary02/plan.json").read_text())
    for case in plan["cases"]:
        command = case["stages"]["ipsae2"]["command"]
        path = Path(command[command.index("--native-receipt") + 1])
        native = json.loads(path.read_text())
        assert native["actual_seed"] == case["seed"]
        assert native["candidate"] == case["candidate"]
        assert native["exit_status"] == 0
        assert native["command"][0].endswith("/boltz")


def test_adopted_actual_canary_scientific_receipts() -> None:
    """Zero-AB can qualify, while native/force/chemistry/assembly remain required."""
    for path in (BASE / "canary02/amber").glob("*/scientific_acceptance.json"):
        receipt = json.loads(path.read_text())
        for field in (
            "native_accepted",
            "force_converged",
            "chemical_after_accepted",
            "endpoint_assembly_accepted",
        ):
            assert receipt[field] is True
        after = receipt["postprocess"]["snapshots"]["after"]
        assert after["target_phi_sign"] == 1
        assert len(after["all_amide_site_rows"]) == 48
    assert (
        len(list((BASE / "canary02/amber").glob("*/scientific_acceptance.json"))) == 8
    )
