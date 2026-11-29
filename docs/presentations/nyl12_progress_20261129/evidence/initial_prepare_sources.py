"""Freeze reviewed November 29 presentation inputs without running science."""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
from datetime import datetime
from pathlib import Path
from typing import Any
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[3]
DEST = Path(__file__).resolve().parent
OLD = DEST.parent / "nyl12_progress_20261127"
CAMP = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
UPDATE = ROOT / "docs/NYL12_UPDATE_20261129.md"
LOG = logging.getLogger(__name__)


def slide(kind: str, title: str, **kwargs: Any) -> dict[str, Any]:
    """Return a slide with explicit scientific provenance and readable type."""
    return {
        "kind": kind,
        "title": title,
        "title_size": 34,
        "font_size": 24,
        "caption_size": 20,
        "sources": [str(UPDATE)],
        **kwargs,
    }


def main() -> None:
    """Preserve previous assets and write the reviewed current narrative."""
    old = json.loads((OLD / "slides.json").read_text())
    shutil.copytree(OLD / "assets", DEST / "assets", dirs_exist_ok=True)
    shutil.copytree(OLD / "evidence", DEST / "evidence", dirs_exist_ok=True)
    shutil.copy2(OLD / "build_deck.py", DEST / "build_deck.py")
    plots = {
        "current_pmf.png": "relay_full_hard_vs_bgp_latest122_20261129_1424_readable_point_only.png",
        "current_overlap.png": "relay_progress_ordered_overlap_latest122_20261129_1424_matrix_only.png",
        "targeted_controls.png": "relay_targeted24_equilibration_overlap_20261129_1420.png",
    }
    inventory: list[dict[str, Any]] = []
    for name, filename in plots.items():
        source = CAMP / "plots" / filename
        shutil.copy2(source, DEST / "assets" / name)
        inventory.append(
            {
                "source": str(source),
                "copy": "assets/" + name,
                "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            }
        )
    # Retain reviewed background; remove obsolete progress and RFD3 claims.
    slides = [
        old["slides"][i - 1]
        for i in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 17, 18, 19]
    ]
    slides[0]["subtitle"] = (
        "PA6 hydrolysis: mechanism, TS-like sequence design and experimental validation"
    )
    slides[0]["notes"] += (
        "\nCurrent build updates all progress claims through 29 November 2026; evidence timestamps remain their observation dates."
    )
    slides[1] = slide(
        "process",
        "TS-like ensembles connect mechanism to sequence testing",
        lanes=[
            {
                "title": "Mechanism",
                "steps": [
                    "WT MD and QM/MM",
                    "Reaction paths and PMFs",
                    "TS-like ensemble",
                ],
            },
            {
                "title": "Redesign",
                "steps": ["LigandMPNN", "Boltz + Amber", "Purified-enzyme tests"],
            },
        ],
        font_size=24,
        notes="Goal: improve Nyl12 PA6 activity. LigandMPNN proposes sequence compatibility with selected reactive ensembles; Boltz tests assemblies and ligand poses; Amber relaxes physically valid structures. Independent MD and expression/maturation/activity tests assess eligible candidates. A verified PES saddle or converged PMF is not a prerequisite for experimental nomination based on supported structural evidence. Claims of computed barrier improvement require matched WT/design calculations. RFD3 is outside the current critical path.",
    )
    slides[2]["rows"] = [
        ["Products measured", "L3 predominates over L2; L4 also assayed."],
        ["Crude lysate", "75 °C, 6 h; K59E replicates disagree."],
        ["Purified WT + designs", "Feasible next test with a small candidate set."],
        ["Assay development", "Primary-amine readout requires buffer change."],
    ]
    slides[2]["notes"] += (
        "\nPI planning: purified WT and a few designs are feasible. A future primary-amine assay needs a compatible buffer; no buffer protocol is claimed validated here."
    )
    slides[11]["notes"] += (
        "\nPreparation: equilibrated WT snapshots → atom/proton mapping audit → MM minimization → DFTB3/MM refinement. Force convergence, chemical retention and geometric acceptance are distinct. No QM waters; link H are virtual boundary atoms."
    )
    slides += [
        slide(
            "image",
            "The relay PMF remains sampling limited",
            image="assets/current_pmf.png",
            takeaway="122 histories • 139,200 retained frames • 300 K",
            caption="Same MBAR weights; different path mappings. Matching uncertainty is computing. No kinetic barrier yet.",
            notes="Latest 14:24 EST freeze adds 200 ps accepted production to the morning pool. Hard maximum 26.6811 kcal/mol at s=0.6875; BGP maximum 27.7439 kcal/mol. Fixed 5 ps production discard once per history. 57 original histories at 100 ps; 33 grid histories at 30 ps; attack-tail/delivery histories at 25 ps. New 24 controls excluded pending eligible production. Matching 200 contiguous 5 ps block-bootstrap global MBAR refits are running; no earlier band is borrowed. Both curves are coordinate densities, not interchangeable barrier estimates. BGP = Branduardi–Gervasio–Parrinello, JCP126,054103 (2007), doi:10.1063/1.2432340:153 reference nodes, lambda56.36835607868901 A^-2 fixed26Nov. BGP geometric node weights define progress; MBAR weights unbias samples.",
            sources=[
                str(CAMP / "analysis/latest122_review_20261129_1424/README.md"),
                "https://doi.org/10.1063/1.2432340",
            ],
        ),
        slide(
            "cards",
            "Projection artifacts and chemical sampling need separate tests",
            cards=[
                {
                    "title": "Path geometry",
                    "text": "A 155° reversal creates the small hard-projection feature near s = 0.54.",
                },
                {
                    "title": "Endpoint basins",
                    "text": "About 95% of unbiased mass lies outside hard s = 0–1; BGP compresses it.",
                },
            ],
            notes="Same-data smooth projection removes the small local feature without changing energies or MBAR weights. The early broad feature persists and includes nonreactive geometric rearrangement. This does not justify smoothing energy values or deleting the E–S path. Morning full-coverage audit:5.64% of unbiased mass lies at hard s<0 and89.46% at s>1. Bounded BGP coordinate compresses those populations. The initial E–S basin is not properly resolved by these 1D displays. Final reporting needs physical(q_acyl,q_act) and(q_acyl,q_del) maps, chemically defined E–S/product basins, transverse-distance support and initialization tests. A kinetic activation free energy is not established.",
        ),
        slide(
            "image",
            "Global overlap does not establish local chemical mixing",
            image="assets/current_overlap.png",
            caption="Histories are ordered by median measured progress; temporal order is preserved within each history.",
            notes="Directed MBAR overlap matrix for the exact latest122 pool. Rows and columns share a deterministic permutation by median observed hard s, with state-ID mapping in publication metadata. Matrix connectivity is necessary but does not prove opposite-start branch agreement, basin coverage or equilibrium. Bin-local weight ESS, selected frame counts and contributing windows are separate support measures. Full evidence and source hashes are in latest122_review_20261129_1424/publication_source_manifest.json.",
            sources=[
                str(
                    CAMP
                    / "analysis/latest122_review_20261129_1424/publication_source_manifest.json"
                )
            ],
        ),
        slide(
            "image",
            "New restraints reach the delivery gap but branches persist",
            image="assets/targeted_controls.png",
            caption="24 controls: accepted 5 ps equilibration; production 1.6–2.7 ps at 14:20 EST. No eligible new samples.",
            notes="Equilibration diagnostic only: raw histogram intersections, not MBAR overlap or equilibrium estimates.16 bridge histories comprise8 original/late pairs;4 pairs have zero q_act overlap. q_act is unbiased: original starts often retain HG1 on N_term and late starts on OG1.4 weak late(q_del coefficient25) controls mean q_del .731/.753,.808/.816A, overshooting the target gap;4 confined(coefficient100) controls mean .483/.517,.593/.615A, reaching roughly.43–.64A. H1/H2 remain on N_term in all2400 accepted equilibration frames. Heavy N_term–N_sub distances not inferred. All jobs continue. Common10ps production estimated17:40–18:00EST,15ps19:35–20:00EST; no convergence ETA. Evaluate eligible production, opposite-start agreement and stable physical-coordinate populations. Persistent q_act branch separation would motivate a qualified joint-coordinate protocol; none is claimed launched.",
            sources=[
                str(
                    CAMP
                    / "plots/relay_targeted24_equilibration_overlap_20261129_1420.json"
                ),
                str(UPDATE),
            ],
        ),
        slide(
            "table",
            "Reactive parents remain provisional ensemble hypotheses",
            columns=["Selection", "Interpretation"],
            widths=[4.2, 8.0],
            table_height=4.1,
            rows=[
                [
                    "Three structural parents",
                    "Sample peak and shoulders of the BGP profile.",
                ],
                [
                    "Candidate regions",
                    "Early feature near 0.42; shoulder near 0.55–0.60.",
                ],
                [
                    "Scientific status",
                    "TS-like geometries; no verified saddle or PMF barrier.",
                ],
                ["Use in redesign", "Compare ensembles; retain E–S compatibility."],
            ],
            notes="Provisional parent recommendation is pending the final source-frame review. Do not label every candidate a true transition state. A verified PES TS requires correct proton inventory, one unstable mode and downhill connectivity. A discrete TI1 minimum is optional. Free-energy bottleneck configurations and PES saddle geometries need not coincide. Existing original MD/TS-backbone designs remain the authorized sequence pool; no replacement RFD3 campaign.",
        ),
        slide(
            "table",
            "Sequence constraints protect the mature catalytic scaffold",
            columns=["Constraint", "Current policy"],
            widths=[4.2, 8.0],
            table_height=4.1,
            rows=[
                ["Per protomer", "101 protected; 227 variable positions."],
                ["Mechanistic subset", "F113, K156, N186, T233, D272, D274."],
                ["Assembly", "Four exact sequence copies; conformations may differ."],
                ["Eligible pool", "12 original MD/TS-backbone designs."],
            ],
            notes="Hard minimum canonical113,156,186,221–235,272–276 in all copies plus structural/interface protections.101 total includes95 other protected+6 mechanistic constraints; these six are not independently proven Nyl12 catalytic residues. K156 is fixed after NylC Lys189 mutagenesis review. L235 is a conservative N-terminal-context protection, without residue-specific catalytic proof. Earlier99-protected/K156-variable24-sequence pilot is diagnostic, not eligible. Canonical Thr233 is the mature N terminus; Amber global numbering929/930 must not replace canonical identity. Use audited101-position receipt and four-copy ties.",
            sources=[
                str(ROOT / "nyl12_sequence_protection.py"),
                str(ROOT / "docs/NYL12_THROUGH_NOV30.md"),
            ],
        ),
        slide(
            "table",
            "Matched predictors have not established an improved design",
            columns=["Current comparison", "Outcome"],
            widths=[4.5, 7.7],
            table_height=4.1,
            rows=[
                [
                    "WT / design03 / design07",
                    "Two seeds × two predictor workflows: 12 models.",
                ],
                ["Native physical quality", "All 12 pass current geometry checks."],
                [
                    "Unguided ligand geometry",
                    "Designs: zero Tier A/B sites; WT: two/four Tier B.",
                ],
                [
                    "Workflow qualification",
                    "Lightning/local replacement remains unqualified.",
                ],
            ],
            notes="Current primary qualification contrasts standard upstream Boltz/server MSA with dedicated LightningBoltz/local MSA; all12 native predictions are physically valid. WT seed2802 gives2 vs4 positive-phi TierB sites; remaining models0; none TierA. Design ipSAE2 lower in local arm. Server-MSA WT crossover agrees with upstream; local query-only predictions vary despite identical saved features, so implementation/preprocessing stochasticity remains under review. No designed activity improvement or validated inactivity follows. Separate historical Pixi LightningBoltz dev-test fork reports2.2.1; branch/commit origin must be recorded. Four unguided L4 molecules are intentional; historical single-substrate contact-guided model30 is a different experiment. Preserve potentials,no_kernels,3 recycles,200 steps,one sample/seed and matched step_scale. Covalent geometry/stereochemistry QC precedes Amber.",
            sources=[
                str(ROOT / "docs/BOLTZ_LIGHTNING_QUALIFICATION_20261128.md"),
                str(ROOT / "docs/NYL12_THROUGH_NOV30.md"),
            ],
        ),
        old["slides"][26],
        slide(
            "table",
            "Nomination can proceed from matched structural evidence",
            columns=["Near-term decision", "Required evidence"],
            widths=[4.1, 8.1],
            table_height=4.1,
            rows=[
                [
                    "Sampling and mechanism",
                    "Test branch mixing, basin coverage and parent sensitivity.",
                ],
                [
                    "Predictor qualification",
                    "Match WT/design features, settings and physical QC.",
                ],
                [
                    "Candidate shortlist",
                    "Assembly, positive φ, catalytic contacts and independent MD.",
                ],
                [
                    "Experimental test",
                    "Purified WT + a few designs: expression, maturation, PA6 activity.",
                ],
            ],
            notes="PI experimental nomination does not require a verified PES TS or converged QM/MM PMF when supported sequence,assembly,structural and dynamic evidence is available. No candidate is presently claimed improved. Chemistry can precede experiments if resources permit or explain later measured improvement; no post hoc tuning to reproduce assay results. Continue current sampling and use deterministic milestone reviews from1December rather than routine repeated LLM monitoring. Future matched300K/348.15K simulations can test assay-temperature relevance; no present temperature extrapolation. Full PMF/TS and pKa qualification remain scientific work, not administrative gates to every experimental test.",
        ),
        old["slides"][29],
    ]
    for item in slides:
        if "notes" not in item or not item["notes"]:
            raise ValueError("Missing scientific notes")
    data = {
        "title": "Mechanism-guided redesign of Nyl12 for PA6 hydrolysis",
        "as_of": datetime.now(ZoneInfo("America/New_York")).isoformat(),
        "scientific_status": "Provisional mechanism and PMF; no activity-validated design",
        "slides": slides,
    }
    (DEST / "slides.json").write_text(
        json.dumps(data, indent=2, ensure_ascii=False) + "\n"
    )
    for path in [
        OLD / "slides.json",
        OLD / "build_deck.py",
        UPDATE,
        ROOT / "docs/PRESENTATION_AND_FIGURE_STYLE.md",
    ]:
        inventory.append(
            {
                "source": str(path),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    (DEST / "input_inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
    LOG.info("Prepared %d reviewed slides in %s", len(slides), DEST)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
