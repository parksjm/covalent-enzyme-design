"""Report physical protein interfaces and matchedWT native confidence separately."""

from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
from itertools import combinations
import json
from pathlib import Path
from statistics import mean
from typing import Any

METRICS = (
    "ipsae2_12",
    "ipsae2_21",
    "chain_pair_ipTM_12_mean",
    "chain_pair_ipTM_21_mean",
)


def _number(raw: str) -> float | None:
    return None if raw == "NA" else float(raw)


def _mean(values: list[float | None]) -> float | None:
    return mean(values) if all(value is not None for value in values) else None


def interface_rows(
    scores: dict[str, Any], sites: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Extract four alpha/beta and six physical protomer native interface scores.

    Args:
        scores: Existing qualified native ipSAE2 object with directional rows.
        sites: Four native site summaries carrying verified alpha/beta identities.

    Returns:
        Ten physical-interface records. Group ipTM is never invented: chain-pair
        ipTM component means are labelled and all native components retained.
    """
    groups = {
        site["physical_site"]: (site["native_alpha"], site["native_beta"])
        for site in sites
    }
    if len(groups) != 4:
        raise ValueError("Exactly four verified physical protomers required")
    chainrows = {
        frozenset([row["raw"]["chn1"], row["raw"]["chn2"]]): row
        for row in scores["runs"]["chain_pairs"]["rows"]
        if row["protein_interface"]
    }
    grouprows = {
        frozenset(
            [
                frozenset(row["raw"]["chn1"].split("+")),
                frozenset(row["raw"]["chn2"].split("+")),
            ]
        ): row
        for row in scores["runs"]["protomers"]["rows"]
        if row["protein_interface"]
        and "+" in row["raw"]["chn1"]
        and "+" in row["raw"]["chn2"]
    }
    result = []
    requests = [
        (
            "intraprotomer",
            name,
            alpha,
            beta,
            (alpha,),
            (beta,),
            chainrows[frozenset([alpha, beta])],
        )
        for name, (alpha, beta) in groups.items()
    ]
    for left, right in combinations(sorted(groups), 2):
        row = grouprows[frozenset([frozenset(groups[left]), frozenset(groups[right])])]
        requests.append(
            (
                "interprotomer",
                f"{left}/{right}",
                left,
                right,
                groups[left],
                groups[right],
                row,
            )
        )
    for kind, label, left, right, chains1, chains2, row in requests:
        source_left = set(row["raw"]["chn1"].split("+"))
        forward = source_left == set(chains1)
        directions = ("12", "21") if forward else ("21", "12")
        components = []
        for a in chains1:
            for b in chains2:
                component = chainrows[frozenset([a, b])]
                direct = component["raw"]["chn1"] == a
                keys = (
                    ("native_iptm12", "native_iptm21")
                    if direct
                    else ("native_iptm21", "native_iptm12")
                )
                components.append(
                    {
                        "chain1": a,
                        "chain2": b,
                        "native_iptm12": _number(component["raw"][keys[0]]),
                        "native_iptm21": _number(component["raw"][keys[1]]),
                        "raw_native": component["raw"],
                    }
                )
        result.append(
            {
                "interface_kind": kind,
                "physical_interface": label,
                "direction12": f"{left}->{right}",
                "direction21": f"{right}->{left}",
                "ipsae2_12": row["ipsae" + directions[0]],
                "ipsae2_21": row["ipsae" + directions[1]],
                "chain_pair_ipTM_12_mean": _mean(
                    [c["native_iptm12"] for c in components]
                ),
                "chain_pair_ipTM_21_mean": _mean(
                    [c["native_iptm21"] for c in components]
                ),
                "chain_pair_components": components,
                "source_run": "chain_pairs" if kind == "intraprotomer" else "protomers",
                "native_ipSAE2_row": row,
                "protein_only": True,
            }
        )
    return result


def matched_tables(
    rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Add per-seed WT differences and descriptive per-interface/type averages.

    Args:
        rows: Native-only physical-interface rows with case/candidate/seed metadata.

    Returns:
        Per-model matchedWT deltas and separate intraprotomer/interprotomer means.
        No metric mixing, threshold, composite, promotion or activity claim occurs.
    """
    WT = {
        (row["seed"], row["interface_kind"], row["physical_interface"]): row
        for row in rows
        if row["candidate"] == "WT"
    }
    flat = []
    for row in rows:
        value = {
            key: item
            for key, item in row.items()
            if key not in ["chain_pair_components", "native_ipSAE2_row"]
        }
        ref = WT.get((row["seed"], row["interface_kind"], row["physical_interface"]))
        value["matched_WT_available"] = ref is not None
        for metric in METRICS:
            value[metric + "_minus_matched_WT"] = (
                row[metric] - ref[metric]
                if ref is not None
                and row[metric] is not None
                and ref[metric] is not None
                else None
            )
        flat.append(value)
    groups: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in flat:
        for label in [row["physical_interface"], "ALL_INTERFACES_SAME_TYPE"]:
            groups[(row["candidate"], row["interface_kind"], label)].append(row)
    aggregates = []
    for (candidate, kind, label), values in sorted(groups.items()):
        result = {
            "candidate": candidate,
            "interface_kind": kind,
            "physical_interface": label,
            "independent_seed_count": len({row["seed"] for row in values}),
            "interface_observation_count": len(values),
        }
        for metric in METRICS:
            for column in [metric, metric + "_minus_matched_WT"]:
                result[column] = _mean([row[column] for row in values])
        aggregates.append(result)
    return flat, aggregates


def _csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(key for row in rows for key in row))
        )
        writer.writeheader()
        writer.writerows(rows)


def publish_confidence(
    report_path: Path, score_root: Path, output: Path
) -> dict[str, Any]:
    """Publish native protein interface tables beside separate contact reports.

    Args:
        report_path: Qualified cohort report retaining native physical chain mapping.
        score_root: Existing native-only per-case ipSAE2 output directories.
        output: New separate destination, never a live scientific output directory.

    Returns:
        Exact ten-interface rows, directional native data, WT differences and means.
    """
    report = json.loads(report_path.read_text())
    rows = []
    missing = []
    inputs = {}
    for native in report["native"]["cases"]:
        cid = native["case"]
        score = score_root / cid / "scores.json"
        if not score.exists():
            missing.append(cid)
            continue
        metadata = report["cohort_attributes"][cid]
        sites = [site["summary"] for site in native["sites"]]
        interfaces = interface_rows(json.loads(score.read_text()), sites)
        inputs[str(score)] = hashlib.sha256(score.read_bytes()).hexdigest()
        rows.extend(
            {
                "case": cid,
                "candidate": metadata["candidate"],
                "seed": metadata["seed"],
                "profile_ids": "|".join(metadata["profile_ids"]),
                **row,
            }
            for row in interfaces
        )
    flat, aggregates = matched_tables(rows)
    output.mkdir(parents=True, exist_ok=False)
    _csv(output / "native_protein_interfaces_matched_WT.csv", flat)
    _csv(output / "native_protein_interface_aggregates.csv", aggregates)
    result = {
        "source_report": str(report_path),
        "source_report_sha256": hashlib.sha256(report_path.read_bytes()).hexdigest(),
        "native_score_sources": inputs,
        "rows": rows,
        "matched_WT_rows": flat,
        "aggregates": aggregates,
        "missing_native_scores": missing,
        "native_confidence_only": True,
        "interpretation": "Protein-only native confidence;4alpha/beta and6interprotomer interfaces. Existing directionalipSAE2. ipTMgroupvalues are labelled means of available native chain-pair components, never mixed with PA6/globalconfidence. Seed consistency supports confidence, not experimental oligomerization or processing proof.",
        "new_thresholds": False,
        "composite_score": False,
    }
    with (output / "native_protein_confidence.json").open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return result
