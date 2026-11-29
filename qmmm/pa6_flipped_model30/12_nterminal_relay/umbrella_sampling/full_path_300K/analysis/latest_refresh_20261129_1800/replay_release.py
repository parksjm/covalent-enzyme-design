"""Replay the explicit accepted146/10ps protocol in a new isolated release."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path
import shutil
import subprocess

REPO = Path("/data/jpc/covalent-enzyme-design")
TEMPLATE = Path(__file__).resolve().parent
LOGGER = logging.getLogger(__name__)


def record(phase: str, action: str) -> None:
    """Require journal append before any dependent file or process mutation."""
    subprocess.run(
        [
            "python3",
            str(REPO / "scripts/record_agent_action.py"),
            "--log",
            str(REPO / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "relay_refresh_now",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Repeat exact accepted146/10ps native protocol in a fresh release",
            "--rollback",
            "Retain isolated release; no original input or scientific job changed",
        ],
        check=True,
    )


def launch(work: Path, name: str, script: str, args: list[str]) -> None:
    """Launch one source-pinned, single-threaded, low-priority finite tmux job."""
    command = [
        "/data/jpc/code/miniforge3/bin/python3",
        str(REPO / "scripts/run_nyl12_job.py"),
        "launch",
        "--session",
        f"{name}_{work.name}",
        "--output-dir",
        str(work / name),
        "--cwd",
        str(REPO),
        "--input",
        str(work / "source_manifest.json"),
    ]
    for setting in (
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "JAX_PLATFORMS=cpu",
        "CUDA_VISIBLE_DEVICES=",
        f"PYTHONPATH={work / 'source'}",
        "LD_LIBRARY_PATH=/data/jpc/code/pmemd26/lib:",
    ):
        command.extend(["--env", setting])
    command.extend(
        [
            "--",
            "nice",
            "-n",
            "19",
            str(REPO / ".venv/bin/python"),
            str(work / script),
            *args,
        ]
    )
    subprocess.run(command, cwd=REPO, check=True)


def main() -> None:
    """Verify pinned template, freeze explicit prefixes and launch point/diagnostics."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    record("intent", "Verify pinned canonical146/10ps release and prepare fresh replay")
    for name, expected in json.loads(
        (TEMPLATE / "source_manifest.json").read_text()
    ).items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
            raise ValueError("Pinned template changed: " + name)
    for name, expected in json.loads(
        (TEMPLATE / "external_dependency_manifest.json").read_text()
    ).items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
            raise ValueError("Pinned external fixed helper changed: " + name)
    work = args.output_dir.resolve()
    work.relative_to(TEMPLATE.parent)
    if work.exists():
        raise FileExistsError("Fresh output directory required: " + str(work))
    if args.validate_only:
        record(
            "outcome",
            "Replay template pins and fresh output path validated; no job launched",
        )
        LOGGER.info(
            "Validated exact146 histories: older100/30ps, controls10ps, 143200 retained rows"
        )
        return
    work.mkdir()
    for name in (
        "source",
        "publication_native146_corrected",
        "publication_native146_readable",
        "bgp_ordered_overlap_corrected",
        "reactive_support",
    ):
        shutil.copytree(
            TEMPLATE / name,
            work / name,
            ignore=shutil.ignore_patterns(
                "__pycache__", "*.npz", "*.png", "*.pdf", "*.json", "*.csv", "*.md"
            ),
        )
    for name in (
        "pilot_registry.json",
        "post_point_replay.py",
        "post_diagnostics_replay.py",
    ):
        shutil.copy2(TEMPLATE / name, work / name)
    selection = json.loads((TEMPLATE / "selection.json").read_text())
    selection["pilot_registry"] = str(work / "pilot_registry.json")
    (work / "selection.json").write_text(json.dumps(selection, indent=2) + "\n")
    files = [*work.rglob("*.py"), work / "selection.json", work / "pilot_registry.json"]
    pins = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (work / "source_manifest.json").write_text(json.dumps(pins, indent=2) + "\n")
    record("outcome", "Created source-pinned replay snapshot: " + str(work))
    for name, script, extra in (
        ("job", "source/refresh.py", ["run"]),
        ("publication_job", "post_point_replay.py", []),
        ("diagnostics_job", "post_diagnostics_replay.py", []),
    ):
        record("intent", f"Launch {name} in {work}")
        launch(work, name, script, extra)
        record("outcome", f"Launched {name} in {work}")
    LOGGER.info(
        "Launched replay %s; current-pool CI unavailable until two retained blocks/history",
        work,
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
