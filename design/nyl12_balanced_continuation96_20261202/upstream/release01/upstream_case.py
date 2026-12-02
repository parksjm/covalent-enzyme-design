"""Execute one source-pinned upstream prediction and unchanged native assessment."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

SOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(SOURCE / "vendor"))
from baseline_predict_case import command  # noqa: E402
from campaign_common import digest, environment, journal, verify, write  # noqa: E402
from prepare_native_msas import audit_csv  # noqa: E402


def load_plan(path: Path) -> dict[str, Any]:
    """Verify the released input, source closure and native MSA query identity."""
    plan = json.loads(path.read_text())
    verify(plan["input_sha256"])
    verify(plan["runtime"]["input_sha256"])
    if plan["authorized"] is not True or plan["target_phi_sign"] != 1:
        raise ValueError("Explicit positive-phi case authorization required")
    case = plan["case"]
    document = json.loads(Path(case["input"]).read_text())
    expected = json.loads(Path(plan["approved_template"]).read_text())
    for index, key in enumerate(("alpha", "beta")):
        query = plan["sequences"][key]
        msa = plan["msa"][index]
        audit_csv(Path(msa), query)
        expected["sequences"][index]["protein"]["sequence"] = query
        expected["sequences"][index]["protein"]["msa"] = msa
    if document != expected:
        raise ValueError("Changed native chains, ligand, templates or sequence/MSA")
    return plan


def native_argv(plan: dict[str, Any]) -> list[str]:
    """Preserve exact qualified baseline CLI, changing only declared seed and paths."""
    case = plan["case"]
    argv = command(
        plan["runtime"],
        Path(case["input"]),
        Path(case["output"]),
        2026112801,
        "upstream_server",
    )
    argv[argv.index("--seed") + 1] = str(case["seed"])
    return argv


def gpu_guard(plan: dict[str, Any]) -> dict[str, Any]:
    """Require the exact UUID/device mapping, no device holder and free CUDA memory."""
    uuid = plan["case"]["gpu_uuid"]
    matching = []
    for path in Path("/proc/driver/nvidia/gpus").glob("*/information"):
        fields = dict(
            line.split(":", 1) for line in path.read_text().splitlines() if ":" in line
        )
        if fields.get("GPU UUID", "").strip() == uuid:
            matching.append(int(fields["Device Minor"].strip()))
    if len(matching) != 1:
        raise ValueError("GPU UUID must map to exactly one native device")
    device = f"/dev/nvidia{matching[0]}"
    holders = subprocess.run(
        ["/usr/bin/fuser", "-v", device], capture_output=True, text=True
    )
    if holders.returncode != 1 or holders.stdout.strip() or holders.stderr.strip():
        raise RuntimeError(
            f"GPU occupied or ownership probe failed: {holders.stdout} {holders.stderr}"
        )
    code = "import json,torch; torch.empty(0,device='cuda'); print(json.dumps(dict(zip(('free_bytes','total_bytes'),torch.cuda.mem_get_info()))))"
    probe = subprocess.run(
        [plan["runtime"]["python"], "-c", code],
        env=environment(plan["runtime"], uuid),
        capture_output=True,
        text=True,
        check=True,
    )
    memory = json.loads(probe.stdout)
    if memory["free_bytes"] < plan["minimum_free_gpu_bytes"]:
        raise RuntimeError("Insufficient free GPU memory")
    return dict(
        accepted=True,
        uuid=uuid,
        minor=matching[0],
        device=device,
        fuser_returncode=holders.returncode,
        holders=[],
        **memory,
        observed_utc=datetime.now(timezone.utc).isoformat(),
    )


def assess_plan(plan: dict[str, Any], work: Path) -> dict[str, Any]:
    """Apply unchanged full native QC with declared candidate identity and source pins."""
    from assess_case import assess

    receipt = json.loads((work / "native_prediction.json").read_text())
    case = plan["case"]
    if (
        receipt["candidate"] != case["candidate"]
        or receipt["actual_seed"] != case["seed"]
    ):
        raise ValueError("Native receipt/case identity mismatch")
    provider = {"sequences": {case["candidate"]: plan["sequences"]}}
    return assess(plan["assessment_config"], receipt, provider, work)


def run(path: Path, qc_only: bool = False) -> None:
    """Predict one released case, retaining process status separately from native QC."""
    plan = load_plan(path)
    case = plan["case"]
    work = Path(case["work"])
    if qc_only:
        assess_plan(plan, work)
        return
    if Path(case["output"]).exists() or (work / "native_prediction.json").exists():
        raise FileExistsError("Prediction requires fresh output and receipt paths")
    work.mkdir(parents=True, exist_ok=True)
    argv = native_argv(plan)
    guard = gpu_guard(plan)
    write(work / "gpu_guard.json", guard)
    receipt = dict(
        candidate=case["candidate"],
        actual_seed=case["seed"],
        arm="upstream_server",
        command=argv,
        gpu_uuid=case["gpu_uuid"],
        status="running",
        started_utc=datetime.now(timezone.utc).isoformat(),
        input_yaml_sha256=digest(Path(case["input"])),
    )
    write(work / "native_prediction.json", receipt)
    journal(plan, "intent", f"Predict {case['identity']}", json.dumps(argv))
    started = time.monotonic()
    with (work / "prediction.log").open("x") as handle:
        result = subprocess.run(
            ["nice", "-n", "10", *argv],
            env=environment(plan["runtime"], case["gpu_uuid"]),
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    receipt.update(
        exit_status=result.returncode,
        prediction_wall_seconds=time.monotonic() - started,
        ended_utc=datetime.now(timezone.utc).isoformat(),
        status="prediction_completed"
        if result.returncode == 0
        else "prediction_failed",
    )
    write(work / "native_prediction.json", receipt)
    journal(
        plan,
        "outcome",
        f"Predict {case['identity']}",
        f"Native exit {result.returncode}",
    )
    result.check_returncode()
    name = Path(case["input"]).stem
    folder = Path(case["output"]) / f"boltz_results_{name}" / "predictions" / name
    receipt["prediction_cif"] = str(folder / f"{name}_model_0.cif")
    receipt["output_sha256"] = {
        str(p): digest(p)
        for p in [
            Path(receipt["prediction_cif"]),
            folder / f"confidence_{name}_model_0.json",
            folder / f"plddt_{name}_model_0.npz",
            folder / f"pae_{name}_model_0.npz",
        ]
    }
    write(work / "native_prediction.json", receipt)
    journal(
        plan,
        "intent",
        f"Native QC {case['identity']}",
        "Same qualified native QC under frozen project source",
    )
    env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": "",
        "PYTHONPATH": plan["project_source"],
    }
    with (work / "native_QC.log").open("x") as handle:
        qc = subprocess.run(
            [
                plan["assessment_config"]["project_python"],
                str(Path(__file__)),
                "--plan",
                str(path),
                "--qc-only",
            ],
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    journal(
        plan,
        "outcome",
        f"Native QC {case['identity']}",
        f"Native QC process exit {qc.returncode}",
    )
    qc.check_returncode()


def main() -> None:
    """Run the explicit per-case plan without implicit retries or output reuse."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, type=Path)
    parser.add_argument("--qc-only", action="store_true")
    args = parser.parse_args()
    run(args.plan.resolve(), args.qc_only)


if __name__ == "__main__":
    main()
