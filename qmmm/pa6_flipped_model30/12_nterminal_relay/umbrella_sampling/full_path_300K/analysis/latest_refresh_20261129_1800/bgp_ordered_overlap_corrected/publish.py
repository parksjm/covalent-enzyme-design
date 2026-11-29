"""Publish the unchanged146 overlap matrix in measured BGP progress order."""
import json
from pathlib import Path

import numpy as np
from nyl12_covalent.relay_pooled_estimator import make_projections
from plot_overlap import publish_overlap


def main() -> None:
    """Preserve history IDs and reorder display only using each history's BGP median."""
    here = Path(__file__).resolve().parent
    work = here.parent
    point = json.loads((work / "point.json").read_text())
    cached = np.load(work / "weights.npz")
    metadata = json.loads((work / "sources.json").read_text())
    bgp = make_projections(cached["q"], metadata["config"])["BGP"]["values"]
    (here / "plots").mkdir(exist_ok=True)
    publish_overlap(point, cached, bgp, here, here)


if __name__ == "__main__":
    main()
