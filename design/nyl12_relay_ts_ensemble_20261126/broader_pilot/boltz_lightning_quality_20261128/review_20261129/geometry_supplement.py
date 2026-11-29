"""Explain failed native amide geometry without an activity inference."""

from __future__ import annotations
import json
from pathlib import Path
from collections import Counter
from typing import Any


def main() -> None:
    """Append concise geometry diagnostics to the retained scientific review."""
    out = Path(__file__).resolve().parent
    sites: list[dict[str, Any]] = json.loads((out / "sites.json").read_text())
    diagnostics = []
    for row in sites:
        r = row["nearest_diagnostic"]
        failures = []
        checks = {
            "OG1-C>3.5A": r["d1"] <= 3.5,
            "oxyhole_d2_or_d3>4.0A": max(r["d2"], r["d3"]) <= 4.0,
            "BD_outside85-125deg": 85 <= r["a_bd"] <= 125,
            "abs_phi_outside60-125deg": 60 <= abs(r["herschlag_phi"]) <= 125,
            "phi_not_positive": r["herschlag_phi"] > 0,
            "invalid_amide_geometry": r["amide_geometry_valid"],
        }
        failures = [key for key, accepted in checks.items() if not accepted]
        diagnostics.append(
            {
                key: row[key]
                for key in ("candidate", "actual_seed", "arm", "canonical_site")
            }
            | {
                "nearest_diagnostic_only": True,
                "amide": r["carbonyl_c"],
                "ligand": r["ligand"],
                "d1": r["d1"],
                "d2": r["d2"],
                "d3": r["d3"],
                "BD": r["a_bd"],
                "phi": r["herschlag_phi"],
                "TierB_failures": failures,
            }
        )
    (out / "geometry_failures.json").write_text(
        json.dumps(diagnostics, indent=2) + "\n"
    )
    lines = [
        "",
        "## Why the designs have no native Tier A/B sites",
        "",
        "Nearest amides below are diagnostics only; all three registers and all four ligands were evaluated first. "
        "Tier B requires OG1–C ≤3.5 Å, both oxyanion-hole distances ≤4.0 Å, BD 85–125°, |phi| 60–125°, "
        "plus the explicit positive-phi and valid-amide requirements. These are pose filters, not activity tests.",
        "",
        "|Candidate|Seed|Arm|OG1–C Å|BD °|phi °|Tier B failed criteria (site counts)|",
        "|---|---|---|---|---|---|---|",
    ]
    for candidate in ("relay_prot101_03", "relay_prot101_07"):
        for seed in (2026112801, 2026112802):
            for arm in ("upstream_server", "lightning_local"):
                group = [
                    r
                    for r in diagnostics
                    if r["candidate"] == candidate
                    and r["actual_seed"] == seed
                    and r["arm"] == arm
                ]
                ranges = [
                    f"{min(r[k] for r in group):.1f}–{max(r[k] for r in group):.1f}"
                    for k in ("d1", "BD", "phi")
                ]
                counts = dict(Counter(f for r in group for f in r["TierB_failures"]))
                lines.append(
                    "|"
                    + "|".join([candidate, str(seed), arm, *ranges, str(counts)])
                    + "|"
                )
    lines += [
        "",
        "Positive phi alone does not establish a useful attack pose: Lightning design03/07 nearest phi is "
        "usually small positive while BD, attack distance and/or oxyanion-hole placement fail. The zero counts "
        "do not establish that either enzyme is inactive. Historical diagnostic runs use a different protocol.",
        "",
        "## Native local MSA pairing audit",
        "",
        "The wrapper invokes dedicated cf37 native compute_msa_colabfold_local_batched with greedy pairing, "
        "the inspected database, two threads and the recorded sensitivity. Logs show all three pairaln searches ran; "
        "there is no evidence of a wrapper switch disabling pairing. cf37 colabfold_local.py uses pair_env=False "
        "and filter=False for paired searches. Its _read_a3m_or_query substitutes query sequence when expected "
        "paired files are absent. TemporaryDirectory removed these raw A3Ms, so final query-only CSV rows cannot "
        "retrospectively distinguish an empty biological paired search from missing-file fallback. "
        "_write_query_db also writes lookup source-file IDs separately for each chain (idx); whether this affects "
        "MMseqs pairing needs an independent native-provider diagnostic before claiming a general limitation. "
        "The observed accepted cache has exactly one paired query row per entity, unlike server cache thousands. "
        "Do not silently repair the cache or attribute the confidence difference to Lightning inference.",
        "",
        "Full replacement is not qualified. The released next diagnostic is WT only: both missing runtime × "
        "saved-MSA cells, two original seeds, same respective GPU, four fresh predictions total, same checkpoint "
        "and numerical options, no MSA requests, no Amber. Runtime/provider identities are explicit in crossover receipts.",
    ]
    with (out / "comparison.md").open("a") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
