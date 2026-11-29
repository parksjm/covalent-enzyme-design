"""Two-seed 03/07 controls released only after the fixed WT scientific gate."""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import time
from typing import Any

CANDIDATES = ("relay_prot101_03", "relay_prot101_07")
SEEDS = (2026112801, 2026112802)


def load(name: str, path: Path) -> Any:
    """Load one explicitly pinned isolated implementation."""
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def allowed_gate(record: dict[str, Any]) -> bool:
    """Require both physical WT passes and at least one retained positive site."""
    return (
        record["matched_design_followup_scientifically_eligible"]
        and record["both_wt_physically_accepted"]
        and record["one_wt_positive_ab_retained"]
        and not record["design_followup_launched"]
    )


def wait_gate(path: Path, timeout_seconds: float) -> dict[str, Any]:
    """Wait for one deterministic WT decision without sampling additional seeds."""
    deadline = time.monotonic() + timeout_seconds
    while not path.exists():
        if time.monotonic() >= deadline:
            raise TimeoutError("WT progression decision not available")
        time.sleep(30)
    return json.loads(path.read_text())


def run(config_path: Path, seed: int, gpu: str) -> None:
    """Run exactly 03 and 07 for one matched seed after the fixed WT gate."""
    config = json.loads(config_path.read_text())
    os.environ["NYL12_PROJECT_ROOT"] = config["root"]
    if seed not in SEEDS or config["candidates"] != list(CANDIDATES):
        raise ValueError("Only fixed 03/07 and the two WT-matched seeds are released")
    follow = load("steering_followthrough", Path(config["followthrough_adapter"]))
    follow.validate_release(config)
    native = load("steering_native_frozen", Path(config["native_runner"]))
    follow.journal(
        config, "intent", f"Conditional 03/07 worker seed{seed}", "Wait fixed WT gate"
    )
    gate = wait_gate(Path(config["wt_gate"]), 24 * 3600)
    out = Path(config["output"])
    out.mkdir(parents=True, exist_ok=True)
    if not allowed_gate(gate):
        follow.write(
            out / f"decision_seed_{seed}.json",
            {
                "status": "stopped_WT_gate",
                "WT_gate": gate,
                "design_predictions_launched": 0,
            },
        )
        follow.journal(
            config,
            "outcome",
            f"Conditional seed{seed} stopped",
            "WT scientific gate failed; no new seeds",
        )
        return
    outcomes = []
    for candidate in CANDIDATES:
        follow.validate_release(config)
        work = Path(config["case_work"][candidate][str(seed)])
        follow.journal(
            config,
            "intent",
            f"Predict and process {candidate} seed{seed}",
            "WT gate passed",
        )
        native.run(work, gpu)
        receipt_path = work / "native_prediction.json"
        receipt = json.loads(receipt_path.read_text())
        receipt.update(
            actual_seed=seed,
            actual_CUDA_VISIBLE_DEVICES=gpu,
            source_case_id_retained=True,
            identity_note="Internal cached input case ID retained; actual RNG seed is explicit command --seed",
        )
        follow.write(receipt_path, receipt)
        per_case = {**config, "active_candidate": candidate}
        result = follow.process_case(per_case, seed, gpu)
        outcomes.append(result)
        follow.write(out / f"worker_{seed}.json", {"cases": outcomes})
        follow.journal(config, "outcome", f"{candidate} seed{seed}", json.dumps(result))
    follow.write(
        out / f"decision_seed_{seed}.json",
        {
            "status": "completed_fixed_matrix",
            "cases": outcomes,
            "design_predictions_launched": 2,
            "extra_seeds_allowed": False,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--seed", type=int, required=True, choices=SEEDS)
    parser.add_argument("--gpu", required=True, choices=("0", "1"))
    args = parser.parse_args()
    run(args.config, args.seed, args.gpu)
