"""Read native Amber stage status without modifying scientific artifacts."""

from pathlib import Path
from datetime import datetime, timezone
import json
import re
import os
import sys
import hashlib


def audit(config: dict) -> dict:
    """Return accepted durations and native current stage counters."""
    now = datetime.now(timezone.utc)
    procs = []
    for p in Path("/proc").iterdir():
        if not p.name.isdigit():
            continue
        try:
            cmd = (p / "cmdline").read_bytes().split(b"\0")
            if cmd and Path(os.fsdecode(cmd[0])).name in ("sander", "sander.MPI"):
                procs.append(
                    {
                        "pid": int(p.name),
                        "cwd": str((p / "cwd").resolve()),
                        "state": (p / "stat").read_text().split()[2],
                    }
                )
        except (FileNotFoundError, PermissionError, ProcessLookupError):
            continue
    rows = []
    for group in config["groups"]:
        root = Path(group["root"])
        prep = json.loads((root / "prepared.json").read_text())
        windows = {w["label"]: w for w in prep["windows"]}
        for label in group.get("labels", list(windows)):
            w = windows[label]
            stages = []
            for s in w["stages"]:
                sd = root / label / s["label"]
                inp = Path(s["input"])
                candidates = [sd, root / inp.parent]
                if inp.is_absolute():
                    candidates.append(inp.parent)
                if group.get("base_root"):
                    candidates.append(Path(group["base_root"]) / label / s["label"])
                sd = next(
                    (
                        p
                        for p in candidates
                        if (p / "run.mdout").exists()
                        or (p / "analysis_acceptance.json").exists()
                    ),
                    sd,
                )
                if not sd.exists():
                    continue
                mdin = (
                    (sd / "run.mdin").read_text() if (sd / "run.mdin").exists() else ""
                )
                dt = re.search(r"\bdt\s*=\s*([0-9.eE+-]+)", mdin, re.I)
                dt = float(dt.group(1)) if dt else None
                recp = sd / "analysis_acceptance.json"
                rec = json.loads(recp.read_text()) if recp.exists() else {}
                pp = sd / "process.json"
                process = json.loads(pp.read_text()) if pp.exists() else {}
                out = sd / "run.mdout"
                txt = ""
                if out.exists():
                    with out.open("rb") as handle:
                        handle.seek(max(0, out.stat().st_size - 150000))
                        txt = handle.read().decode(errors="replace")
                info = (
                    (sd / "mdinfo").read_text(errors="replace")
                    if (sd / "mdinfo").exists()
                    else ""
                )
                txt += "\n" + info
                ns = re.findall(
                    r"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*([\d.eE+-]+)\s+TEMP\(K\)\s*=\s*([\d.eE+-]+)",
                    txt,
                )
                live = [p for p in procs if Path(p["cwd"]).resolve() == sd.resolve()]
                stages.append(
                    {
                        "path": str(sd),
                        "label": s["label"],
                        "kind": s["kind"],
                        "target_steps": s["steps"],
                        "dt_ps": dt,
                        "accepted": rec.get("accepted", False),
                        "sampled_duration_ps": rec.get("sampled_duration_ps"),
                        "receipt_sha256": hashlib.sha256(recp.read_bytes()).hexdigest()
                        if recp.exists()
                        else None,
                        "receipt_health": rec.get("electronic_history"),
                        "process": process,
                        "native_mdinfo": info,
                        "last_nstep": int(ns[-1][0]) if ns else None,
                        "last_temperature_K": float(ns[-1][2]) if ns else None,
                        "output_mtime_utc": datetime.fromtimestamp(
                            out.stat().st_mtime, timezone.utc
                        ).isoformat()
                        if out.exists()
                        else None,
                        "live": live,
                        "fatal_markers": re.findall(
                            r"^.*(?:SCC-DFTB:.*(?:fail|error)|FATAL|Error opening|No space left|Segmentation fault).*$",
                            txt,
                            re.I | re.M,
                        )[-5:],
                    }
                )
            rows.append(
                {
                    "group": group["name"],
                    "host": config["host"],
                    "label": label,
                    "planned_production_ps": sum(
                        s["steps"] * 0.0005
                        for s in w["stages"]
                        if s["kind"] == "production"
                    ),
                    "stages": stages,
                }
            )
    return {
        "utc": now.isoformat(),
        "host": config["host"],
        "rows": rows,
        "native_sander_process_count": len(procs),
        "free_bytes": os.statvfs(config["groups"][0]["root"]).f_bavail
        * os.statvfs(config["groups"][0]["root"]).f_frsize,
    }


if __name__ == "__main__":
    print(json.dumps(audit(json.loads(sys.argv[1]))))
