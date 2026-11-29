"""Summarize frozen native sampling audit snapshots."""

from pathlib import Path
from datetime import datetime, timedelta
from zoneinfo import ZoneInfo
import collections
import hashlib
import json


def summarize(directory: Path) -> dict:
    """Return per-group accepted production and measured checkpoint ETAs."""
    sources, rows = [], []
    for host in ["azalea", "violet", "geranium", "verbena", "bsd-a100"]:
        path = directory / (
            f"native_{host}_mdinfo.json"
            if host in ["azalea", "verbena", "bsd-a100"]
            else f"native_{host}_retry.json"
        )
        if not path.exists():
            path = directory / f"native_{host}.json"
        data = json.loads(path.read_text())
        sources.append(
            {
                "path": str(path),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "observed_utc": data["utc"],
                "free_GiB": data["free_bytes"] / 2**30,
            }
        )
        if host == "azalea":
            earlier = json.loads((directory / "native_azalea_retry.json").read_text())
            data["rows"] += [row for row in earlier["rows"] if row["group"] == "main57"]
        for row in data["rows"]:
            row["observed_utc"] = data["utc"]
            row["accepted_ps"] = sum(
                stage.get("sampled_duration_ps") or 0
                for stage in row["stages"]
                if stage["accepted"] and stage["kind"] == "production"
            )
            if row["group"] == "old_targets4":
                lineage = json.loads(
                    (directory / "old_targets30_receipts.json").read_text()
                )
                evidence = [item for item in lineage if item["window"] == row["label"]]
                assert len(evidence) == 6 and all(
                    item["accepted"]
                    and item["expected_sha256"] == item["actual_sha256"]
                    for item in evidence
                )
                row["accepted_ps"] = sum(
                    item["sampled_duration_ps"] for item in evidence
                )
                row["extension_lineage_receipts"] = evidence
            row["retained_ps"] = max(0, row["accepted_ps"] - 5)
            row["current_raw_production_ps"] = row["accepted_ps"]
            live = [
                stage
                for stage in row["stages"]
                if any(proc["state"] not in ["T", "t", "Z"] for proc in stage["live"])
                and not stage["accepted"]
            ]
            row["live_stages"] = [stage["label"] for stage in live]
            row["eta"] = {}
            if live:
                stage = live[0]
                now = datetime.fromisoformat(data["utc"])
                first_start = min(
                    datetime.fromisoformat(item["process"]["started_utc"])
                    for item in row["stages"]
                    if item["process"].get("started_utc")
                )
                elapsed = (now - first_start).total_seconds()
                printed_lower_bound = (
                    stage["last_nstep"] if stage["last_nstep"] is not None else 0
                )
                done = (
                    sum(
                        item["target_steps"]
                        for item in row["stages"][: row["stages"].index(stage)]
                        if item["accepted"]
                    )
                    + printed_lower_bound
                )
                row["unprinted_current_stage_lower_bound_used"] = (
                    stage["last_nstep"] is None
                )
                rate = done / elapsed
                row["rate_steps_s"] = rate
                row["live_nstep"] = stage["last_nstep"]
                if stage["kind"] == "production":
                    row["current_raw_production_ps"] += (
                        printed_lower_bound * stage["dt_ps"]
                    )
                # done is a verified accepted-stage plus printed-current lower bound.
                for target in [10, 15]:
                    production, required = 0, 0
                    for item in row["stages"]:
                        if item["kind"] == "production":
                            if production < target:
                                required += min(
                                    item["target_steps"],
                                    (target - production) / item["dt_ps"],
                                )
                            production += item["target_steps"] * item["dt_ps"]
                        elif production < target:
                            required += item["target_steps"]
                    row["eta"][str(target)] = (
                        (now + timedelta(seconds=max(0, required - done) / rate))
                        .astimezone(ZoneInfo("America/New_York"))
                        .isoformat()
                    )
            rows.append(row)
    grouped = collections.defaultdict(list)
    for row in rows:
        grouped[row["group"] + "@" + row["host"]].append(row)
    summaries = []
    for group, entries in grouped.items():
        live = [row for row in entries if row["live_stages"]]
        summary = {
            "group_host": group,
            "histories": len(entries),
            "accepted_ps_counts": dict(
                collections.Counter(row["accepted_ps"] for row in entries)
            ),
            "retained_ps_counts": dict(
                collections.Counter(row["retained_ps"] for row in entries)
            ),
            "live_count": len(live),
            "current_raw_production_ps_range": [
                min(row["current_raw_production_ps"] for row in entries),
                max(row["current_raw_production_ps"] for row in entries),
            ],
            "tail_fatal_markers": [
                marker
                for row in entries
                for stage in row["stages"]
                for marker in stage["fatal_markers"]
            ],
            "failed_completed_electronic_histories": sum(
                stage["accepted"]
                and (stage.get("receipt_health") or {}).get("passed") is False
                for row in entries
                for stage in row["stages"]
            ),
        }
        if live:
            summary.update(
                {
                    "rate_steps_s_range": [
                        min(row["rate_steps_s"] for row in live),
                        max(row["rate_steps_s"] for row in live),
                    ],
                    "common10_eta_EST": max(row["eta"]["10"] for row in live),
                    "common15_eta_EST": max(row["eta"]["15"] for row in live),
                }
            )
        summaries.append(summary)
    return {
        "sources": sources,
        "summary": summaries,
        "histories": rows,
        "sampling_converged": False,
        "controller_frozen_122_retained_frames": 139200,
        "most_extensive_native_122_retained_frames": 140800,
        "eta_method": "Verified accepted-stage steps plus current printed NSTEP, divided by campaign elapsed wall time from first native process.json started_utc. If current stage has no first printed counter yet, its unknown progress is explicitly bounded below by zero; completed stages still determine conservative throughput. Includes excluded ramps/equilibration, stage startup and processing overhead. Sustained-rate projection; future acceptance and analysis time additional. No convergence ETA.",
    }


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    result = summarize(folder)
    assert len(result["histories"]) == 174
    assert sum(item["live_count"] for item in result["summary"]) == 52
    assert (
        sum(
            item["histories"]
            for item in result["summary"]
            if item["group_host"].startswith("main57")
        )
        == 57
    )
    assert (
        sum(
            item["retained_ps"]
            for item in result["histories"]
            if item["group"]
            not in [
                "joint28",
                "late_direct_qdel_controls_azalea",
                "bridge_direct_qdel_controls_azalea",
                "confined_direct_qdel_controls_azalea",
            ]
        )
        * 20
        == 140800
    )
    (folder / "sampling_audit.json").write_text(json.dumps(result, indent=2))
    lines = [
        "# Native relay sampling audit",
        "",
        "| Group/host | N | Accepted ps/history | Retained ps/history | Live | Current raw production ps | Common 10 / 15 ETA EST |",
        "| --- | ---: | --- | --- | ---: | --- | --- |",
    ]
    for item in result["summary"]:
        eta = " / ".join(
            item.get(key, "—")[:16].replace("T", " ")
            for key in ["common10_eta_EST", "common15_eta_EST"]
        )
        lines.append(
            f"| {item['group_host']} | {item['histories']} | {item['accepted_ps_counts']} | {item['retained_ps_counts']} | {item['live_count']} | {item['current_raw_production_ps_range']} | {eta} |"
        )
        print(json.dumps(item))
    lines += [
        "",
        result["eta_method"],
        "",
        "Native 122-history pool now has 140,800 retained frames; collector baseline stays frozen at 139,200. First 5 ps production discarded exactly once per history. All durations come from accepted native receipts, not directory labels. Live-tail checks do not replace complete electronic-history acceptance. No jobs or scientific configurations changed.",
    ]
    (folder / "sampling_audit.md").write_text("\n".join(lines) + "\n")
    path = folder / "violet_all_sander_processes.json"
    data = json.loads(path.read_text())
    for row in data["processes"]:
        if "/05_neutral_reaction_path/" in row["cwd"]:
            row["campaign_classification"] = "direct_neutral_path_US"
    data["counts"] = dict(
        collections.Counter(
            row["campaign_classification"] + "@" + row["state"]
            for row in data["processes"]
        )
    )
    path.write_text(json.dumps(data, indent=2))
