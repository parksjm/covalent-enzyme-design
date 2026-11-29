"""Record bounded per-registry native progress without touching workers."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib
import json
import logging
import math
from pathlib import Path
import re
import sys


def collect(registry: Path, output: Path) -> None:
    """Join each registered history to its live native process and stage output."""
    config = json.loads(registry.read_text())
    sys.path.insert(0, config["source_snapshot"])
    verify = importlib.import_module("nyl12_covalent.relay_targeted").verify_target
    checked = []
    for path, sha in sorted(
        {(row["prepared"], row["prepared_sha256"]) for row in config["workers"]}
    ):
        verify(Path(path), sha)
        checked.append(dict(prepared=path, prepared_sha256=sha))
    native = {}
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit():
            continue
        try:
            command = (proc / "cmdline").read_bytes().replace(b"\0", b" ").decode()
            if not command.split() or not command.split()[0].endswith("/sander"):
                continue
            native[str((proc / "cwd").resolve(strict=True))] = int(proc.name)
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    workers = []
    for row in config["workers"]:
        base = Path(row["prepared"]).parent / row["label"]
        state_path = base / "window_status.json"
        state = (
            json.loads(state_path.read_text())
            if state_path.exists()
            else {"status": "not_started"}
        )
        stage = base / state.get("stage", "UNSTARTED")
        mdout = stage / "run.mdout"
        text = ""
        if mdout.exists():
            with mdout.open("rb") as stream:
                stream.seek(max(0, mdout.stat().st_size - 65536))
                text = stream.read().decode(errors="replace")
        mdinfo = stage / "mdinfo"
        progress_text = mdinfo.read_text() if mdinfo.exists() else text
        steps = re.findall(r"NSTEP\s*=\s*(\d+)", progress_text)
        thermo = {}
        for key, pattern in {
            "time_ps": r"TIME\(PS\)\s*=\s*([-+\d.Ee]+)",
            "temperature_K": r"TEMP\(K\)\s*=\s*([-+\d.Ee]+)",
            "biased_potential_energy_kcal_mol": r"EPtot\s*=\s*([-+\d.Ee]+)",
        }.items():
            matches = re.findall(pattern, progress_text)
            thermo[key] = float(matches[-1]) if matches else None
        workers.append(
            dict(
                label=row["label"],
                group=row["group"],
                status=state["status"],
                stage=state.get("stage"),
                pid=native.get(str(stage)),
                latest_printed_step=int(steps[-1]) if steps else None,
                **thermo,
                finite_printed_thermodynamics=all(
                    value is not None and math.isfinite(value)
                    for value in thermo.values()
                ),
                native_output_bytes=mdout.stat().st_size if mdout.exists() else 0,
                electronic_failure_seen=bool(
                    re.search(r"SCC.*(?:NOT CONVERGED|FAILED)", text, re.I)
                ),
            )
        )
    report = dict(
        utc=datetime.now(timezone.utc).isoformat(),
        workers=workers,
        registered=len(workers),
        live_native=sum(row["pid"] is not None for row in workers),
        sampling_converged=False,
        all_prepared_source_hashes_passed=True,
        checked_preparations=checked,
        helper_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    )
    output.write_text(json.dumps(report, indent=2) + "\n")
    logging.info(
        "Native progress: %s/%s live; finite printed thermodynamics %s/%s; all prepared/source hashes PASS",
        report["live_native"],
        report["registered"],
        sum(row["finite_printed_thermodynamics"] for row in workers),
        len(workers),
    )


def main() -> None:
    """Run one read-only progress snapshot with explicit registry and new output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    collect(args.registry, args.output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
