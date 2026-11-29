"""Apply final readability corrections using validated existing numerical arrays."""

from __future__ import annotations

import distances
import extra_views
import numpy as np
import overview_final
from matrix import WORK, context
from panels import histograms, support
from run_bundle import journal


def main() -> None:
    """Rerender display text only; no CSV reprocessing, estimator or resampling."""
    journal(
        "intent",
        "Final display spacing/text correction using frozen numerical arrays; no refits",
    )
    source, point, cache, s, order, _ = context()
    overview_final.main()
    histograms(source, cache, s, order)
    support(source, point, cache, s)
    data = np.load(WORK / "distance_arrays.npz")
    distances.load = lambda source, cache: data
    distances.render(source, cache, s)
    extra_views.main()
    journal(
        "outcome",
        "Final display correction complete; no new estimators or chronology changes",
    )


if __name__ == "__main__":
    main()
