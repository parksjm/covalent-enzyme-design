"""Validate prepared native inputs and derive exact qualified CLI payloads."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from baseline_predict_case import command as baseline_command
from campaign_common import digest, verify
from prepare_native_msas import audit_csv, validate_request

BASE = Path(__file__).resolve().parents[1]


def document_check(
    document: dict[str, Any], candidate: dict[str, Any], msa: list[str]
) -> None:
    """Require exact native protein queries, four unguided L4 and declared alignments."""
    template = json.loads(
        Path(
            json.loads((BASE / "config.json").read_text())[
                "approved_native_query_template"
            ]
        ).read_text()
    )
    template["sequences"][0]["protein"]["sequence"] = candidate["alpha_sequence"]
    template["sequences"][1]["protein"]["sequence"] = candidate["beta_sequence"]
    for entity, path in zip(template["sequences"][:2], msa, strict=True):
        entity["protein"]["msa"] = path
    if document != template:
        raise ValueError("Native query/copy/ligand/template/MSA payload differs")


def native_command(config: dict[str, Any], case: dict[str, Any]) -> list[str]:
    """Reuse baseline argument payload, changing only explicit declared seed/paths."""
    if (
        case["candidate"] not in config["expected_candidates"]
        or case["seed"] not in config["seeds"]
    ):
        raise ValueError("Unreleased candidate or seed")
    original_seed = (2026112801, 2026112802)[config["seeds"].index(case["seed"])]
    result = baseline_command(
        config["native_runtime"],
        Path(case["input"]),
        Path(case["output"]),
        original_seed,
        "upstream_server",
    )
    result[result.index("--seed") + 1] = str(case["seed"])
    return result


def validate(config: dict[str, Any], check_msa: bool = False) -> dict[str, Any]:
    """Check all prepared six cases; require native query-alignment audits when requested."""
    from nyl12_covalent.relay_ensemble_sequences import audit_sequence

    verify(config["input_sha256"])
    request = json.loads(Path(config["server_request"]).read_text())
    validate_request(request)
    if len(config["cases"]) != 6 or config["seeds"] != [2026113001, 2026113002]:
        raise ValueError("Require exact six-model two-seed matrix")
    by_name = {row["candidate"]: row for row in config["candidates"]}
    wt = by_name["WT"]
    native = {
        **dict.fromkeys("ABCD", wt["alpha_sequence"]),
        **dict.fromkeys("EFGH", wt["beta_sequence"]),
    }
    if check_msa:
        ready = json.loads(
            (Path(request["output_directory"]) / "ready.json").read_text()
        )
        if ready["status"] != "ready" or ready["request_sha256"] != digest(
            Path(config["server_request"])
        ):
            raise ValueError("Fresh native MSA request/receipt identity mismatch")
        verify(ready["input_sha256"])
    for case in config["cases"]:
        row = by_name[case["candidate"]]
        audited = audit_sequence(
            ":".join([row["alpha_sequence"]] * 4 + [row["beta_sequence"]] * 4),
            native,
            config["mask"],
        )
        if audited["mutation_count"] != row["mutation_count"]:
            raise ValueError("Canonical mutation count differs")
        msa = [
            str(
                Path(request["output_directory"])
                / "msa"
                / f"{case['candidate']}_{index}.csv"
            )
            for index in range(2)
        ]
        document_check(json.loads(Path(case["input"]).read_text()), row, msa)
        native_command(config, case)
        if check_msa:
            for path, query in zip(
                msa, [row["alpha_sequence"], row["beta_sequence"]], strict=True
            ):
                audit_csv(Path(path), query)
    return dict(
        accepted=True,
        cases=6,
        distinct_sequences=3,
        four_ligands_each=True,
        native_arguments_matched=True,
        source_pins_verified=True,
        MSA_status="query-alignment audited"
        if check_msa
        else "not fetched; mandatory --check-msa before inference",
        launch_authorized=False,
    )


def main() -> None:
    """Run offline validation; optionally audit previously fetched native MSAs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-msa", action="store_true")
    args = parser.parse_args()
    validate(json.loads((BASE / "config.json").read_text()), args.check_msa)


if __name__ == "__main__":
    main()
