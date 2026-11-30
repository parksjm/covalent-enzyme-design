# Pooled umbrella-sampling viewer

This is a pooled biased US ensemble, not a continuous reaction. All 2752 physical
frames and 19967 atoms are retained unchanged, sorted stably by TRUE frozen BGP s
from reactive_support/frames.npz (s), not the hard-polyline extrapolated coordinate.
The prior viewer incorrectly described the hard coordinate as BGP. Both values
are explicit per-frame metadata: true_BGP_s and hard_projected_s.

Open view_path.vmd for an ILLUSTRATIVE VIEWER INITIALIZATION at verified bound ES
frame 29 (zero-based), frozen pool row 130299, within the first BGP bin. This
choice is an illustration, not a filter, population claim, or representative
weighted draw. Every rare/nonproductive lower-index frame remains accessible.
Open view_all_samples.vmd to start at frame 0 and inspect the entire same ensemble.

Bound example native geometry: OG1-C 3.16639 A; oxyanion contacts Phe 3.08315 A,
Asn 2.88862 A; BD 110.3173 degrees; phi +88.8296 degrees; HG1-OG1 0.94153 A.
Native source: reactant_boundary6/activation_boundary_01_original_es,
08_production_5ps, raw frame 100, production 30 ps (prior movie frame 44).

Physical mapping, colors, 0.2-A radii, static C-C edges, dynamic cutoff 1.4 A,
protein camera, and depthcue off are preserved. All-frame byte identities,
frozen-native CV parity, complete Tcl fixtures, and actual uncapped pull filters
are checked. Native VMD is unavailable here; no graphical image was rendered.
PMFs, simulation jobs, and scientific inputs were not changed. Exact sampling
horizons and source receipts remain in manifest.json.
