"""Build a portable, provenance-checked AAAA model inspection package."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = Path(__file__).resolve().parent
PIN = (
    ROOT
    / "analysis/paired_design_ranking_312_20261202/follower_release01/cycles/checkpoint_20261203T160648Z"
)
LEGACY = (ROOT / "analysis/nyl12_design_inspection/current").resolve()


def sha(path: Path) -> str:
    """Return the exact artifact identity."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    """Read CSV records."""
    with path.open() as handle:
        return list(csv.DictReader(handle))


def merged(source: Path, target: Path) -> dict[str, int]:
    """Change beta-chain IDs, retaining mature cleavage with explicit TER records."""
    lines = source.read_text().splitlines(keepends=True)
    mapping = dict(zip("EFGH", "ABCD", strict=True))
    result = []
    residues: dict[str, set[int]] = {c: set() for c in "ABCD"}
    boundaries = 0
    last = None
    original_chain = None
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            if original_chain is not None and line[21] != original_chain:
                result.append("TER\n")
                if last is not None and last[1] == 232:
                    boundaries += 1
            original_chain = line[21]
        if line.startswith(("ATOM  ", "HETATM", "TER   ")) and len(line) > 21:
            chain = mapping.get(line[21], line[21])
            line = line[:21] + chain + line[22:]
        if line.startswith("TER") and last is not None and last[1] == 232:
            boundaries += 1
        if line.startswith("ATOM  "):
            chain, residue = line[21], int(line[22:26])
            assert chain in residues
            residues[chain].add(residue)
            last = chain, residue
        result.append(line)
    assert all(value == set(range(1, 329)) for value in residues.values())
    assert boundaries == 4, (source, boundaries)
    assert {line[21] for line in result if line.startswith("HETATM")} == set("IJKL")
    target.write_text("".join(result))
    originals = [x for x in lines if x.startswith(("ATOM  ", "HETATM"))]
    exported = [x for x in result if x.startswith(("ATOM  ", "HETATM"))]
    for old, new in zip(originals, exported, strict=True):
        assert old[:21] == new[:21] and old[22:] == new[22:]
    return {"protein_residues": 1312, "preserved_maturation_TER": boundaries}


def main() -> None:
    """Freeze the input pin and export each unique AAAA model and WT seed."""
    logging.basicConfig(level=logging.INFO)
    ranking = json.loads((PIN / "ranking_authoritative.json").read_text())
    paired = {
        row["candidate"]
        for row in rows(PIN / "all_sequence_status.csv")
        if row["state"] == "complete" and row["worst_seed_A"] == "4"
    }
    assert len(paired) == 11
    selected = {}
    for case in ranking["cases"]:
        sites = [
            site for site in case.get("sites", []) if site["stage"] == "Amber_relaxed"
        ]
        if case["candidate"] == "WT" or (
            case["state"] == "complete"
            and len(sites) == 4
            and all(s["tier"] == "A" for s in sites)
        ):
            selected[case["case"]] = case
    legacy_metrics = {
        (r["informative_alias"], r["seed"]): r
        for r in rows(LEGACY / "model_metrics_full.csv")
    }
    models = []
    for case in selected.values():
        receipt = Path(case["acceptance_receipt"])
        acceptance = json.loads(receipt.read_text())
        assert acceptance["case"] == case["case"]
        assert all(
            acceptance[k] is True
            for k in (
                "native_accepted",
                "force_converged",
                "chemical_after_accepted",
                "endpoint_assembly_accepted",
            )
        )
        evidence = Path(acceptance["postprocess"]["canonical_evidence"])
        source = evidence / (case["case"] + "_after/canonical_precursor.pdb")
        manifest = dict(
            (line.split(maxsplit=1)[1], line.split()[0])
            for line in (evidence / "MANIFEST.sha256").read_text().splitlines()
        )
        assert sha(source) == manifest[str(source.relative_to(evidence))]
        models.append(
            dict(
                case=case["case"],
                alias=case["informative_alias"],
                seed=str(case["seed"]),
                candidate=case["candidate"],
                source=str(source),
                source_sha256=sha(source),
                acceptance_receipt=str(receipt),
                acceptance_receipt_sha256=sha(receipt),
                input_cohort="pinned312",
            )
        )
    for record in rows(LEGACY / "AAAA_models.csv"):
        name = Path(record["PDB"]).stem
        match = legacy_metrics[record["alias"], record["seed"]]
        name = match["case"]
        if name in selected:
            continue
        source = LEGACY / record["PDB"]
        assert sha(source) == match["source_pdb_sha256"]
        models.append(
            dict(
                case=name,
                alias=record["alias"],
                seed=record["seed"],
                candidate=match["candidate"],
                source=str(source),
                source_sha256=sha(source),
                acceptance_receipt=match["acceptance_receipt"],
                acceptance_receipt_sha256=match["acceptance_receipt_sha256"],
                input_cohort="historical_AAAA",
            )
        )
    for model in models:
        model["group"] = (
            "WT_controls"
            if model["candidate"] == "WT"
            else "paired_AAAA"
            if model["candidate"] in paired
            else "individual_AAAA"
        )
        model["object"] = model["alias"].replace("-", "_") + "_seed_" + model["seed"]
        model["pdb"] = "models/" + model["alias"] + "_seed_" + model["seed"] + ".pdb"
        target = OUT / model["pdb"]
        target.parent.mkdir(exist_ok=True)
        model["validation"] = merged(Path(model["source"]), target)
        model["sha256"] = sha(target)
    models.sort(
        key=lambda r: (r["group"] != "WT_controls", r["group"], r["alias"], r["seed"])
    )
    assert sum(m["group"] == "WT_controls" for m in models) == 2
    assert sum(m["group"] == "paired_AAAA" for m in models) == 22
    report = dict(
        observed_utc=datetime.now(UTC).isoformat(),
        ranking_pin=str(PIN),
        ranking_sha256=sha(PIN / "ranking_authoritative.json"),
        selection="all complete AAAA models in pinned312 plus historical AAAA union; two WT",
        paired_candidates=sorted(paired),
        models=models,
    )
    (OUT / "models.json").write_text(json.dumps(report, indent=2) + "\n")
    logging.info("Exported %d models from %s", len(models), PIN)


if __name__ == "__main__":
    main()
