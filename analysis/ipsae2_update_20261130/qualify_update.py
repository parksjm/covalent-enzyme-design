"""Qualify isolated latest ipSAE2 against preserved native scoring inputs."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from ipsae.objects import build_objects
from ipsae.readers import load_model

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
BASE = ROOT / "analysis/ipsae2_qualification_20261128"
LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return a file's SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path: Path) -> list[dict[str, str]]:
    """Read the upstream TSV with its header intact."""
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_json(path: Path, value: object) -> None:
    """Write new finite evidence without replacing an earlier result."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def run(argv: list[str], log: Path) -> None:
    """Execute one exact command and retain its process record."""
    with log.open("x") as handle:
        process = subprocess.run(argv, stdout=handle, stderr=subprocess.STDOUT)
    write_json(
        log.with_suffix(".process.json"),
        {
            "argv": argv,
            "returncode": process.returncode,
            "pythonpath": os.environ["PYTHONPATH"],
        },
    )
    process.check_returncode()


def independent(pae: np.ndarray, tokens: object, left: object, right: object) -> float:
    """Evaluate one directional formula on original token indices."""
    frames = left.indices[tokens.iloc[left.indices].frame_valid.to_numpy()]
    sub = np.asarray(pae[np.ix_(frames, right.indices)], dtype=float)
    types = tokens.iloc[right.indices].type.to_numpy()
    has_protein = np.any(types == "prot")
    cutoff = np.any(np.isin(types, ["prot", "nuc"]))
    mask = sub <= 10.0 if cutoff else np.ones_like(sub, dtype=bool)
    count = mask.sum(axis=1)
    scale = np.full(len(frames), 2.0)
    if has_protein:
        length = mask[:, types == "prot"].sum(axis=1)
        scale = np.maximum(1.0, 1.24 * np.cbrt(np.maximum(length, 1) - 15) - 1.8)
    values = np.where(mask, 1 / (1 + (sub / scale[:, None]) ** 2), 0).sum(axis=1)
    means = np.divide(values, count, out=np.zeros_like(values), where=count > 0)
    return float(means.max())


def main() -> None:
    """Run upstream tests and two actual native comparison canaries."""
    run(
        [sys.executable, "-m", "pytest", "-q", str(OUT / "source/tests")],
        OUT / "upstream_pytest.log",
    )
    cases = ["WT_seed_20261126", "relay_prot101_06_seed_20261126"]
    pairs = {
        m["case_id"]: m["protomer_groups"]
        for m in json.loads((BASE / "physical_pairing.json").read_text())["models"]
    }
    results = []
    for case in cases:
        dest = OUT / case
        dest.mkdir()
        receipt = BASE / f"{case}_native_mapping.json"
        mapping = json.loads(receipt.read_text())
        assert mapping["accepted"]
        artifacts = {k: Path(v["path"]) for k, v in mapping["artifacts"].items()}
        before = {k: digest(v) for k, v in artifacts.items()}
        inputs = [str(artifacts[k]) for k in ("cif", "pae", "confidence")]
        common = [sys.executable, "-m", "ipsae", *inputs, "--all-pairs"]
        for label, flags in {
            "legacy": ["--protein-min-d0", "1.0"],
            "new_default": [],
            "regions": [
                "--protein-min-d0",
                "1.0",
                "--region",
                "A:113+156+186=AlphaCatalytic",
                "A:221-232=TailLoop",
                "E:1+40+42=BetaCatalytic",
                "--group",
                "A:AlphaCatalytic+E:BetaCatalytic=DiagnosticSite",
                "A+B+C+D+E+F+G+H=AllProtein",
            ],
            "protomers": [
                "--protein-min-d0",
                "1.0",
                *sum((["--group", "+".join(g)] for g in pairs[case]), []),
            ],
        }.items():
            # Region demo uses actual physically paired beta chain per model.
            if label == "regions":
                beta = pairs[case][0][1]
                flags = [f.replace("E:", beta + ":") for f in flags]
            run(
                [*common, *flags, "--output-file", str(dest / f"{label}.tsv")],
                dest / f"{label}.log",
            )
        baseline = read_rows(BASE / f"numerical_attempt01/{case}/chain_pairs.tsv")
        legacy = read_rows(dest / "legacy.tsv")
        assert legacy == baseline, "Legacy-option chain-pair parity failed"
        protomers = read_rows(dest / "protomers.tsv")
        assert protomers == read_rows(
            BASE / f"numerical_attempt01/{case}/protomers.tsv"
        )
        default = read_rows(dest / "new_default.tsv")
        changed = sum(a != b for a, b in zip(legacy, default, strict=True))
        data = load_model(inputs, verbose=False)
        beta = pairs[case][0][1]
        regions = [
            "A:113+156+186=AlphaCatalytic",
            "A:221-232=TailLoop",
            f"{beta}:1+40+42=BetaCatalytic",
        ]
        groups = [
            f"A:AlphaCatalytic+{beta}:BetaCatalytic=DiagnosticSite",
            "A+B+C+D+E+F+G+H=AllProtein",
        ]
        objects = {o.key: o for o in build_objects(data.tokens, regions, groups)}
        errors = []
        for row in read_rows(dest / "regions.tsv"):
            left = objects[(row["chn1"], row["mol1"])]
            right = objects[(row["chn2"], row["mol2"])]
            for key, a, b in [("ipsae12", left, right), ("ipsae21", right, left)]:
                if row[key] != "NA":
                    errors.append(
                        abs(float(row[key]) - independent(data.pae, data.tokens, a, b))
                    )
        assert max(errors) < 5.1e-7
        assert before == {k: digest(v) for k, v in artifacts.items()}
        results.append(
            {
                "case": case,
                "legacy_chain_pair_rows": len(legacy),
                "legacy_protomer_rows": len(protomers),
                "legacy_exact_parity": True,
                "new_default_changed_rows": changed,
                "region_directional_checks": len(errors),
                "region_max_absolute_error": max(errors),
                "artifacts": {
                    k: {"path": str(v), "sha256": before[k]}
                    for k, v in artifacts.items()
                },
                "native_artifacts_unchanged": True,
                "mapping_sha256": digest(receipt),
            }
        )
        LOGGER.info("Accepted actual native canary %s", case)
    write_json(
        OUT / "acceptance.json",
        {
            "software_acceptance": True,
            "production_changed": False,
            "scientific_activity_claim": False,
            "cases": results,
        },
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
