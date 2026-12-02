"""Publish prospective312 canonical inspections without altering the216publisher."""

from __future__ import annotations

from datetime import UTC, datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
OUTPUT = HERE.parent
CAMPAIGN = ROOT / "design/nyl12_balanced_continuation96_20261202"
sys.path.insert(0, str(HERE / "src"))
from nyl12_covalent.design_inspection import publish  # noqa: E402
from nyl12_covalent.design_inspection_incremental import collect_ready  # noqa: E402


def read(path: Path) -> dict:
    """Read exact authoritative JSON."""
    return json.loads(path.read_text())


def digest(path: Path) -> str:
    """Hash one exact source or artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, value: dict) -> None:
    """Atomically replace a current state view."""
    temporary = path.with_suffix(".next.json")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    os.replace(temporary, path)


def journal(phase: str, action: str) -> None:
    """Record the declared bounded publication operation."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "inspection312_publisher01",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI keep generating; approved96continuation and312prospectivepublication",
            "--rollback",
            "New312namespace only; preserve216publisher and all snapshots",
        ],
        check=True,
    )


def cycle() -> dict:
    """Join unchanged216reports and new96qualified incremental reports."""
    for name, expected in read(HERE / "closure.json")["source_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Changed frozen312inspection source: {name}")
    original = (ROOT / "analysis/nyl12_design_inspection/current").resolve(strict=True)
    base = read(original / "inspection_authoritative.json")["policy"]
    incremental = CAMPAIGN / "downstream/publication_config01.json"
    extra = []
    status = "waiting_new96_downstream_builder"
    if incremental.exists():
        config = read(incremental)
        release = Path(config["release"])
        if (release / "builder_spec.json").exists() and (
            release / "cohort_metadata.json"
        ).exists():
            extra = collect_ready(config, OUTPUT, sys.executable)
            status = "collecting_qualified96"
    sources = base["sources"] + extra
    config_path = OUTPUT / "effective_source_allowlist.json"
    write(config_path, {**base, "sources": sources})
    signature = hashlib.sha256(
        json.dumps(
            [
                (str(p), digest(p) if p.exists() else None)
                for spec in sources
                for key in ["ranking", "report"]
                for p in [Path(spec[key])]
            ]
        ).encode()
    ).hexdigest()
    state_path = OUTPUT / "state.json"
    previous = read(state_path) if state_path.exists() else {}
    if signature != previous.get("source_signature"):
        snapshot = publish(config_path, OUTPUT)
    else:
        snapshot = previous["snapshot"]
    result = {
        "observed_utc": datetime.now(UTC).isoformat(),
        "source_signature": signature,
        "snapshot": str(snapshot),
        "state": status,
        "new96_qualified_batches": len(extra),
        "original216_snapshot": str(original),
    }
    write(state_path, result)
    return result


def main() -> None:
    """Follow exact evidence changes every300seconds within fixed48hours."""
    deadline = datetime.fromisoformat(
        read(CAMPAIGN / "plan.json")["deadline"]
    ).timestamp()
    while time.time() < deadline:
        journal(
            "intent",
            "Check prospective312qualifiedpublication inputs; no science launches",
        )
        result = cycle()
        journal("outcome", json.dumps(result, sort_keys=True))
        time.sleep(min(300, max(0, deadline - time.time())))


if __name__ == "__main__":
    main()
