#!/usr/bin/env python3
"""Run eight native qualifications then the explicitly authorized 48-sample pilot."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.tail_profile_gates import digest, verify_hashes, write_new  # noqa: E402

ROOT = Path("/data/jpc/covalent-enzyme-design")
GPU = "GPU-ec7e1af2-0974-2893-d34b-411eee82bbd6"


def journal(phase: str, action: str, result: str) -> None:
    """Append the batch gate or native process event, failing closed on error."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "tail_profile_qualification",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Root-approved 8 native forwards then 48 raw LigandMPNN draws on Violet GPU0",
            "--rollback",
            "Preserve attempts and logs; signal only verified own tmux process if requested",
            "--result",
            result,
        ],
        check=True,
    )


def run_native(argv: list[str], prefix: Path, environment: dict[str, str]) -> None:
    """Record exact native command, logs, exit and journal around one subprocess."""
    journal("intent", "Execute frozen native tail pilot stage", json.dumps(argv))
    write_new(prefix.with_suffix(".command.json"), argv)
    try:
        with prefix.with_suffix(".log").open("x") as handle:
            result = subprocess.run(
                argv,
                env=environment,
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=False,
                timeout=10800,
            )
    except (OSError, subprocess.TimeoutExpired) as error:
        write_new(
            prefix.with_suffix(".process.json"),
            {"error": repr(error), "accepted": False},
        )
        journal("outcome", "Native tail stage failed", repr(error))
        raise
    write_new(prefix.with_suffix(".process.json"), {"exit_code": result.returncode})
    journal(
        "outcome",
        "Native tail stage returned",
        f"exit={result.returncode}; log={prefix.with_suffix('.log')}",
    )
    result.check_returncode()


def preflight(python: str, output: Path, environment: dict[str, str]) -> None:
    """Require no GPU0 file holders and actual native-environment CUDA allocation."""
    holder = subprocess.run(
        ["fuser", "-v", "/dev/nvidia0"], capture_output=True, text=True, check=False
    )
    if holder.returncode != 1 or holder.stdout.strip():
        raise RuntimeError(
            f"GPU0 not free or fuser failed: {holder.stdout} {holder.stderr}"
        )
    code = "import json,torch; assert torch.cuda.is_available(); x=torch.empty(1,device='cuda'); free,total=torch.cuda.mem_get_info(); assert free>40*1024**3; print(json.dumps(dict(accepted=True,torch=torch.__version__,torch_origin=torch.__file__,cuda=torch.version.cuda,free_bytes=free,total_bytes=total,device=torch.cuda.get_device_name())))"
    probe = subprocess.run(
        [python, "-c", code],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )
    (output / "native_cuda_probe.stderr").write_text(probe.stderr)
    (output / "native_cuda_probe.stdout").write_text(probe.stdout)
    probe.check_returncode()
    receipt = json.loads(probe.stdout)
    receipt.update(
        observed_utc=datetime.now(timezone.utc).isoformat(),
        gpu_uuid=GPU,
        holders=[],
        fuser_returncode=holder.returncode,
    )
    write_new(output / "native_gpu_preflight.json", receipt)


def main() -> None:
    """Execute only this fixed profile/parent/budget matrix, without predictions."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("root_gpu_gate", type=Path)
    parser.add_argument("campaign", type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    verify_hashes(manifest["source_sha256"])
    if json.loads(args.root_gpu_gate.read_text())["accepted"] is not True:
        raise ValueError("Root GPU gate not accepted")
    work = args.campaign / "native_qualification01"
    work.mkdir(exist_ok=False)
    python = manifest["baseline"]["python"]
    environment = {
        **os.environ,
        **manifest["baseline"]["environment"],
        "CUDA_VISIBLE_DEVICES": GPU,
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    journal(
        "intent", "GPU0 native preflight and qualification matrix", str(args.manifest)
    )
    preflight(python, work, environment)
    journal(
        "outcome",
        "GPU0 native preflight accepted",
        str(work / "native_gpu_preflight.json"),
    )
    cli = Path(__file__).with_name("run_nyl12_tail_profiles.py")
    receipts = []
    try:
        for request_path in manifest["qualification_requests"]:
            request = json.loads(Path(request_path).read_text())
            name = f"{request['profile']['profile_id']}_{request['template']['id']}"
            destination = work / name
            run_native(
                [python, str(cli), "qualify-native", request_path, str(destination)],
                work / f"{name}_native",
                environment,
            )
            receipt = destination / "scientific_acceptance.json"
            if json.loads(receipt.read_text())["accepted"] is not True:
                raise ValueError(f"Native scientific qualification failed: {name}")
            receipts.append({"path": str(receipt), "sha256": digest(receipt)})
        release_path = args.campaign / "generation_release01.json"
        write_new(
            release_path,
            {
                "approved": True,
                "authority": "Root explicit bounded release 2026-11-30; eight native qualifications required",
                "manifest_sha256": digest(args.manifest),
                "samples_per_parent_profile": 6,
                "raw_budget": 48,
                "profile_ids": list(manifest["profiles"]),
                "parent_ids": manifest["proposed_parent_ids"],
                "qualification_receipts": receipts,
                "gpu_probe": {
                    "path": str(args.root_gpu_gate),
                    "sha256": digest(args.root_gpu_gate),
                },
                "cuda_visible_devices": GPU,
                "seed": 2026113001,
            },
        )
        generation = args.campaign / "generation_run01"
        run_native(
            [
                python,
                str(cli),
                "generate-native",
                str(args.manifest),
                str(release_path),
                str(generation),
            ],
            args.campaign / "generation_native01",
            environment,
        )
        accepted = json.loads((generation / "scientific_acceptance.json").read_text())
        if accepted["accepted"] is not True:
            raise ValueError("Generation output failed scientific acceptance")
        write_new(
            work / "terminal.json",
            {
                "terminal": True,
                "accepted": True,
                "native_qualification_count": 8,
                "raw_count": accepted["raw_count"],
                "unique_count": accepted["unique_count"],
            },
        )
    except Exception as error:
        journal("outcome", "Finite tail native batch failed", repr(error))
        write_new(
            work / "terminal.json",
            {
                "terminal": True,
                "accepted": False,
                "error": repr(error),
                "accepted_native_qualifications": len(receipts),
            },
        )
        raise


if __name__ == "__main__":
    main()
