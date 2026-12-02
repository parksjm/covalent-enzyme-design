"""Join qualified cohort cases without changing the registered ranking algorithm."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance
from nyl12_covalent.sequence_ranking_normalize import normalize

ROOT = Path("/data/jpc/covalent-enzyme-design")
SEEDS = ["2026113003", "2026113004"]
SITES = ("AE", "BF", "CG", "DH")


def sha(path: Path) -> str:
    """Return the exact file digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_case(old: dict | None, new: dict) -> dict:
    """Prefer qualified complete evidence, then newest available observation."""
    priority = {"complete": 2, "failed": 1, "pending": 0}
    if old is None or priority[new["state"]] >= priority[old["state"]]:
        return new
    return old


class Inputs:
    """Collect source identities and exact per-case qualified tables."""

    def __init__(self) -> None:
        self.hashes: dict[str, str] = {}
        self.selected: dict[str, dict] = {}
        self.attributes: dict[str, dict] = {}
        self.wt: list[dict] = []
        self.pending: list[dict] = []
        self.failures: dict[str, dict] = {}

    def load(self, path: Path) -> Any:
        """Read JSON and retain its identity."""
        self.hashes[str(path.resolve())] = sha(path)
        return json.loads(path.read_text())

    def csv(self, path: Path) -> list[dict]:
        """Read a source table and retain its identity."""
        self.hashes[str(path.resolve())] = sha(path)
        with path.open() as handle:
            return list(csv.DictReader(handle))

    def collect(self, snapshot: Path) -> dict:
        """Join cases from the immutable inspection's complete source allowlist."""
        meta = self.load(snapshot / "inspection_authoritative.json")
        planned = self.load(
            ROOT
            / "design/nyl12_balanced_expansion_20261201/downstream/release01/cohort_metadata.json"
        )["cases"]
        self.attributes.update(
            {x["case_id"]: x for x in planned} if isinstance(planned, list) else planned
        )
        additional = self.load(
            Path(__file__).resolve().parents[1] / "new96_metadata.json"
        )["cases"]
        self.attributes.update({x["case_id"]: x for x in additional})
        for spec in meta["policy"]["sources"]:
            rp, fp = Path(spec["ranking"]), Path(spec["report"])
            if not rp.exists() or not fp.exists():
                self.pending.append(
                    {**spec, "reason": "qualified_report_not_available"}
                )
                continue
            rank, report = self.load(rp), self.load(fp)
            assert rank["target_phi_sign"] == report["target_phi_sign"] == 1
            mp = rp.parent / "metrics_authoritative.json"
            if not mp.exists():
                mp = Path(rank["input"]["path"])
            metrics = self.load(mp)
            self.hashes.update(overlay_acceptance(metrics, fp))
            normalized = {c["case"]: c for c in normalize(metrics, SEEDS) if c["case"]}
            attrs = self.load(Path(report["cohort_manifest"]))["cases"]
            if isinstance(attrs, list):
                attrs = {x["case_id"]: x for x in attrs}
            self.attributes.update(attrs)
            self.failures.update({f["case"]: f for f in report["failures"]})
            native = {c["case"]: c for c in report["native"]["cases"]}
            command = report["all_parent_RMSD"]["command"]
            directory = Path(command[command.index("--output") + 1])
            rmsds = self.csv(directory / "catalytic_sites.csv")
            backbone = self.csv(directory / "summary.csv")
            for row in metrics["tables"]["cases_wide.csv"]:
                case = row["case"]
                if case not in normalized:
                    continue
                if case in native:
                    n = native[case]
                    cif = Path(n["native_cif"])
                    self.hashes[str(cif)] = sha(cif)
                    for score in metrics.get("native_group_scores", []):
                        if score["case"] == case and score["group_kind"] == "contact5":
                            assert score["coordinate_stage"] == "native"
                            assert score["native_cif_sha256"] == sha(cif)
                    if row["candidate"] == "WT":
                        self.wt.append(
                            {
                                "cohort": spec["name"],
                                "case": case,
                                "native_cif_sha256": sha(cif),
                            }
                        )
                item = {
                    "state": normalized[case]["state"],
                    "row": row,
                    "metrics": metrics,
                    "rmsds": rmsds,
                    "backbone": backbone,
                    "cohort": spec["name"],
                    "report": str(fp),
                    "native": native.get(case),
                }
                self.selected[case] = select_case(self.selected.get(case), item)
        return meta

    def merged(self) -> tuple[dict, list[dict]]:
        """Construct the registered schema without imputing missing evidence."""
        merged = {
            "schema_version": 1,
            "target_phi_sign": 1,
            "tables": {"cases_wide.csv": [], "all_amide_assignments.csv": []},
            "native_group_scores": [],
            "native_alpha_pairs": [],
        }
        rmsds = []
        for case, item in self.selected.items():
            row = dict(item["row"])
            attr = self.attributes[case]
            if case in self.failures and item["state"] != "complete":
                row["native_qc"] = "failed_source_report"
                row["source_report_failure"] = self.failures[case]
            row.update(
                actual_substitutions_per_precursor=attr["mutation_count"],
                mutable_positions_per_precursor=attr.get("mask_count"),
                source_cohort=item["cohort"],
                source_report=item["report"],
            )
            if attr.get("mask_count") and not row["candidate"].startswith("tail_"):
                flags = (
                    "T9fix-L235fix"
                    if attr["profile_id"] == "control101"
                    else "T9var-L235fix"
                    if attr["profile_id"] == "tail9_only"
                    else "T9fix-L235var"
                    if attr["profile_id"] == "L235_only"
                    else "T9var-L235var"
                )
                row["informative_alias"] = (
                    f"N12-v{attr['mask_count']}-{flags}-{row['candidate']}"
                )
            for b in item["backbone"]:
                if (
                    b["model"] == case
                    and b["state"] == "Amber"
                    and b["parent"] == "maximum_bin_primary_01"
                ):
                    row["Amber_backbone_RMSD_maximum_bin_primary_01"] = b[
                        "tetramer_backbone_rmsd_A"
                    ]
            merged["tables"]["cases_wide.csv"].append(row)
            m = item["metrics"]
            merged["tables"]["all_amide_assignments.csv"].extend(
                r for r in m["tables"]["all_amide_assignments.csv"] if r["case"] == case
            )
            for key in ("native_group_scores", "native_alpha_pairs"):
                merged[key].extend(r for r in m.get(key, []) if r["case"] == case)
            rmsds.extend(r for r in item["rmsds"] if r["model"] == case)
        represented = {r["case"] for r in merged["tables"]["cases_wide.csv"]}
        for case, attr in self.attributes.items():
            if case not in represented:
                merged["tables"]["cases_wide.csv"].append(
                    {
                        "case": case,
                        "candidate": attr.get("candidate", attr.get("candidate_id")),
                        "seed": attr["seed"],
                        "informative_alias": attr.get(
                            "informative_alias",
                            attr.get("candidate", attr.get("candidate_id")),
                        ),
                        "actual_substitutions_per_precursor": attr.get(
                            "mutation_count"
                        ),
                        "mutable_positions_per_precursor": attr.get("mask_count"),
                    }
                )
        for row in merged["tables"]["cases_wide.csv"]:
            case = row["case"]
            if case in self.failures and (
                case not in self.selected or self.selected[case]["state"] != "complete"
            ):
                row["native_qc"] = "failed_source_report"
                row["source_report_failure"] = self.failures[case]
        return merged, rmsds
