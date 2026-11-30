"""Freeze current relay evidence and update the presentation without calculations."""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/morning_latest_canonical_20261130"
)


def main() -> None:
    """Preserve reviewed background and replace obsolete relay checkpoint slides."""
    evidence = HERE / "evidence/relay_20261130"
    evidence.mkdir()
    manifest = []
    for relative in [
        "results/point/point.json",
        "results/point/request.json",
        "results/point_summary.json",
        "results/ordered_overlap.json",
        "results/temporal_halves.json",
        "results/weighted_support.json",
        "results/acceptance.json",
        "results/canonical_sources.json",
        "azalea_ci_accelerated/safe_reader/results/native_state.json",
    ]:
        source = WORK / relative
        destination = evidence / source.name
        shutil.copy2(source, destination)
        manifest.append(
            {
                "source": str(source),
                "snapshot": str(destination.relative_to(HERE)),
                "sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
            }
        )
    source = ROOT / "docs/presentations/nyl12_progress_20261129/slides.json"
    deck = json.loads(source.read_text())
    common = {
        "kind": "image",
        "title_size": 36,
        "caption_size": 22,
        "takeaway": "174 histories • 151,200 retained frames • 300 K",
        "sources": [str(WORK / "results"), "https://doi.org/10.1063/1.2432340"],
    }

    def slide(title: str, image: str, caption: str, notes: str) -> dict:
        return {
            **common,
            "title": title,
            "image": "assets/" + image,
            "caption": caption,
            "notes": notes,
        }

    relay = [
        slide(
            "The relay PMF remains provisional",
            "relay_pmf.png",
            "Point estimates; matching 200-refit intervals pending. Sampling is not converged.",
            "November 30 canonical snapshot: 174 histories, 151200 retained production frames. "
            "Fixed original production discard applied once per history; concatenate native history segments. "
            "Exact global MBAR point arrays; smooth BGP maximum 26.1881416 kcal/mol at s=0.6875. "
            "This is a coordinate-density maximum relative to first BGP bin, not a kinetic activation barrier. "
            "Physical endpoint basin definition remains unresolved. Hard nearest-segment maximum 25.079005; "
            "coordinate-density maxima are not interchangeable. No earlier uncertainty band borrowed. "
            "Matching canonical200 refits still running at evidence freeze; see native_state.json. "
            "The fixed BGP geometric projection and MBAR reweighting perform distinct roles.",
        ),
        deck["slides"][19],
        slide(
            "MBAR connects all 174 histories",
            "relay_overlap.png",
            "Directed overlap; global connectivity does not establish chemical mixing.",
            "Exact directed MBAR matrix from the same 174-history point estimate. Both axes use "
            "the identical permutation: measured median q_acyl, then q_act, then q_del. "
            "All history IDs and measured median coordinates are in ordered_overlap.json. "
            "Logarithmic display floor 1e-8; no histogram-overlap threshold is inferred. "
            "This physical lexicographic order differs from prior median-progress order and is stated explicitly. "
            "Connectivity is necessary but does not establish equilibrium, independent sampling, or opposite-start agreement.",
        ),
        slide(
            "Histories span distinct physical positions",
            "relay_positions.png",
            "Measured window medians; color shows proton delivery q_del. Distances are in Å.",
            "Replotted exact measured medians from ordered_overlap.json. Each point is one retained history; "
            "points are neither restraint targets nor transition-state locations. q_acyl=d(C_scissile,N_leaving)−d(C_scissile,OG1); "
            "q_act=d(OG1,HG1)−d(Nalpha,HG1); q_del=d(Nalpha,HG1)−d(N_leaving,HG1). "
            "See frozen analysis request/native CV definition for exact delivery hydrogen and mapping. "
            "Euclidean proximity alone does not prove overlap or chemical exchange. Separate full-slide panel avoids reducing labels.",
        ),
        slide(
            "Temporal halves remain inconclusive",
            "relay_halves.png",
            "Separate MBAR fits of each history’s chronological halves; uncertainty pending.",
            "Each half contains 75600 frames, split in native time order after the single original discard. "
            "Separate global MBAR fits, identical bins and fixed reporter reference. BGP maxima "
            "26.0331938 and 26.3065 kcal/mol; maximum absolute bin difference 1.574 kcal/mol. "
            "Inspect temporal_halves.json for exact values. Similar maxima do not exclude hidden states, "
            "initialization bias, long correlations or unresolved reference-basin compression.",
        ),
        slide(
            "Low weight ESS limits interpretation",
            "relay_support.png",
            "Bin-local Kish weight ESS measures weight concentration, not independent samples.",
            "Exact weighted_support.json arrays; ESS=(sum w)^2/sum(w^2) within each fixed BGP bin. "
            "Three late-progress bins have ESS around 3–7 despite many frames. "
            "Raw frame count, contributing histories and bin-local weight ESS are distinct. "
            "Next gates: matching uncertainty refits; resolved physical endpoint basins; branch/initialization "
            "agreement; orthogonal-coordinate and effective-sampling checks. No convergence or barrier claim.",
        ),
    ]
    deck["slides"][18:23] = relay
    deck["scientific_status"] = (
        "November30 canonical174 point estimate; matching CI pending; sampling not converged; no activation-barrier claim"
    )
    (HERE / "slides.json").write_text(json.dumps(deck, indent=2) + "\n")
    (HERE / "input_inventory.json").write_text(
        json.dumps({"parent_deck": str(source), "inputs": manifest}, indent=2) + "\n"
    )
    logging.info(
        "Prepared %d slides and %d evidence snapshots",
        len(deck["slides"]),
        len(manifest),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
