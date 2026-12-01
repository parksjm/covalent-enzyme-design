"""Count modeled precursor identities in explicitly indexed TS redesign cohorts."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "design/nyl12_relay_ts_ensemble_20261126"
OUT = ROOT / "analysis/nyl12_modeled_sequence_inventory_20261201/run02"


def main() -> None:
    """Write sequence-free identity counts from actual native prediction evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    output = parser.parse_args().output
    sources: dict[str, str] = {}
    observations: list[dict] = []

    def read(path: Path) -> dict | list:
        payload = path.read_bytes()
        sources[str(path)] = hashlib.sha256(payload).hexdigest()
        return json.loads(payload)

    def add(cohort: str, case: str, seq: str, path: Path) -> None:
        if not path.is_file():
            raise ValueError(f"Missing claimed native prediction: {path}")
        if len(seq) != 328 or set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
            raise ValueError("Invalid precursor sequence")
        observations.append(
            dict(
                cohort=cohort,
                case=case,
                precursor_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                WT=case.startswith("WT_"),
                native_file=str(path),
            )
        )

    tail = ROOT / "design/nyl12_tail_pilot_20261129/downstream"
    meta = read(tail / "release02/cohort_metadata.json")
    sequences = {
        x["case_id"]: x["alpha_sequence"] + x["beta_sequence"] for x in meta["cases"]
    }
    report = read(tail / "release04/metrics/final_full_metrics.json")
    for row in report["native"]["cases"]:
        add("tail48", row["case"], sequences[row["case"]], Path(row["native_cif"]))

    for name, directory, report_relative in [
        (
            "combined8",
            BASE / "full_variability_expansion_20261130",
            "downstream/release01/metrics/final_full_metrics.json",
        ),
        (
            "core314_16",
            BASE / "full_variability_expansion_20261130/core314_comparison",
            "downstream/continuation02/release02/metrics/final_full_metrics.json",
        ),
    ]:
        cohort = read(
            directory
            / "upstream"
            / (
                "cohort_release02.json"
                if name == "core314_16"
                else "cohort_release01.json"
            )
        )
        seqs = {}
        for candidate in cohort["candidates"]:
            record = read(Path(candidate["record"]))
            seqs[candidate["candidate"]] = (
                record["alpha_sequence"] + record["beta_sequence"]
            )
        report = read(directory / report_relative)
        for row in report["native"]["cases"]:
            case = row["case"]
            seq = (
                sequences[case]
                if case.startswith("WT_")
                else seqs[case.rsplit("_seed_", 1)[0]]
            )
            add(name, case, seq, Path(row["native_cif"]))

    for directory in [
        "original_backbone_matched_20261127",
        "original_backbone_followup_0507_20261128",
    ]:
        root = BASE / "broader_pilot" / directory
        plan = read(root / "prediction_plan.json")
        for candidate in plan["candidates"]:
            seq = candidate["sequences"]["alpha"] + candidate["sequences"]["beta"]
            for seed in plan["seeds"]:
                case = f"{candidate['candidate']}_seed_{seed}"
                files = list(
                    (root / "prediction/cases" / case).glob(
                        "runs/*/predictions/*/*model_0.cif"
                    )
                )
                if len(files) > 1:
                    raise ValueError("Ambiguous native model evidence")
                if files:
                    add(directory, case, seq, files[0])
    root = BASE / "three_state_generation_20261129/six_model_controls_20261129"
    config = read(root / "config.json")
    seqs = {
        x["candidate"]: x["alpha_sequence"] + x["beta_sequence"]
        for x in config["candidates"]
    }
    for case in config["cases"]:
        files = list(Path(case["output"]).glob("**/*model_0.cif"))
        if len(files) > 1:
            raise ValueError("Ambiguous six-model native prediction")
        if files:
            add(
                "three_state_selected2",
                case["identity"],
                seqs[case["candidate"]],
                files[0],
            )
    root = ROOT / "design/nyl12_balanced_expansion_20261201"
    cohort = read(root / "upstream/cohort_all.json")
    seqs = {}
    for candidate in cohort["candidates"]:
        record = read(Path(candidate["record"]))
        seqs[candidate["candidate"]] = (
            record["alpha_sequence"] + record["beta_sequence"]
        )
    present = {p.name for p in (root / "upstream/cases").iterdir() if p.is_dir()}
    for case in cohort["cases"]:
        if case["candidate"] == "WT" or case["identity"] not in present:
            continue
        files = list(Path(case["work"]).glob("runs/*/predictions/*/*model_0.cif"))
        if len(files) > 1:
            raise ValueError("Ambiguous balanced native prediction")
        if files:
            add("balanced144", case["identity"], seqs[case["candidate"]], files[0])
    totals = {}
    for cohort in sorted({x["cohort"] for x in observations}):
        rows = [x for x in observations if x["cohort"] == cohort]
        totals[cohort] = dict(
            native_case_observations=len(rows),
            unique_designs=len({x["precursor_sha256"] for x in rows if not x["WT"]}),
        )
    result = dict(
        scope="Seven explicitly indexed recent TS redesign cohorts; not all historical modeling projects",
        unique_modeled_design_sequences=len(
            {x["precursor_sha256"] for x in observations if not x["WT"]}
        ),
        unique_WT_sequences=len(
            {x["precursor_sha256"] for x in observations if x["WT"]}
        ),
        model_file_observations=len(observations),
        unique_native_files=len({x["native_file"] for x in observations}),
        cohorts=totals,
        source_sha256=sources,
        observations=observations,
        interpretation="Native files include chemically rejected outputs; unique precursor counts exclude WT and do not multiply sites or seeds.",
    )
    output.mkdir(parents=True, exist_ok=False)
    (output / "inventory.json").write_text(json.dumps(result, indent=2) + "\n")
    logging.basicConfig(level=logging.INFO)
    logging.info(
        "Unique modeled design sequences: %d", result["unique_modeled_design_sequences"]
    )


if __name__ == "__main__":
    main()
