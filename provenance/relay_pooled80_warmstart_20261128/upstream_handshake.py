"""Explicit completion handshake for an immutable replacement analysis job."""

from __future__ import annotations
import json
from pathlib import Path


def upstream_ready(config_path: Path) -> bool:
    """Validate job identity, then require both accepted bootstrap groups.

    Args:
        config_path: Explicit paths and expected runner for the replacement job.

    Returns:
        Whether the exact replacement job completed both prescribed groups.

    Raises:
        ValueError: The process identity or completed-group receipt differs.
        RuntimeError: The upstream process terminated unsuccessfully.
    """
    config = json.loads(config_path.read_text())
    status = json.loads(Path(config["status"]).read_text())
    if status["command"][-1] != config["runner"]:
        raise ValueError("Unexpected upstream runner identity")
    if status["exit_status"] is None:
        return False
    if status["exit_status"] != 0:
        raise RuntimeError("Replacement upstream CI failed; review required")
    progress = json.loads(Path(config["progress"]).read_text())
    if progress.get("process_complete") is not True or progress.get(
        "completed_chunks_frames"
    ) != ["100", "50"]:
        raise ValueError("Upstream completion missing prescribed bootstrap groups")
    for path in config["group_files"]:
        group = json.loads(Path(path).read_text())
        if not group or any(
            len(item["replicates_pmf"]) != 200 for item in group.values()
        ):
            raise ValueError("Upstream bootstrap group must contain all200 draws")
    return True
