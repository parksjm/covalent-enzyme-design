# Complete profile publication, 29 November 2026

The new `relay_full_hard_vs_bgp_20261129_1418` and
`relay_full_bgp_20261129_1418` PNG/PDF files show the complete **frozen,
verified 122-history / 135,200-frame pool** in `analysis/refresh_20261129`.
They do not assert that every subsequently completed trajectory block has
been included. They use the original numerical PMFs and matching existing
200 paired, within-history contiguous 5 ps block-bootstrap refits. No MBAR,
bootstrap, MD or energy smoothing was performed for this publication.

BGP means **Branduardi–Gervasio–Parrinello**, after the authors of the smooth
path collective variable. Each observation receives a distance-weighted
average of reference-node progress values, rather than one hard nearest
segment assignment. This changes the probability density and coordinate
measure; it does not smooth the plotted energies. The fixed parameters remain
153 uniform arclength nodes and lambda 56.36835607868901 inverse square Å.

The curves retain their distinct native reference cells centered at s=0.0125.
The two cells contain different sets of observations; numerical heights
between coordinates cannot be interpreted as an improved chemical barrier.
The full BGP maximum is 27.747916 kcal/mol at s=0.6875, with existing pointwise
conditional 95% interval 27.391434–28.077573 kcal/mol at that fixed bin.
The hard-coordinate maximum is 26.671827 kcal/mol at the same bin, with
26.350922–27.004277 kcal/mol interval. Neither interval is an uncertainty
interval for a maximum selected separately in every refit.

The 40 BGP bins are occupied; 50 of 60 hard bins are occupied. PMF/intervals
are undefined in the ten empty hard bins. Both coordinates retain weight
ESS below ten at s=0.7625 and 0.8125; the hard projection also has sparse
outer endpoint bins, identified in `acceptance.json`. Open plot diamonds mark
these low-ESS bins. Raw counts, mass, weight ESS and maximum single-frame
weight fractions are exported without rounding in `full_profiles.json` and
`support_by_bin.csv`. ESS is a weight-concentration statistic, not a count
of independent time samples.

The early broad feature persists; the small hard-coordinate maximum near
0.55 does not. However, 95.1% of global unbiased mass lies outside hard
0–1 and is compressed into bounded BGP endpoint regions. This prevents
promoting BGP to a final global kinetic reaction coordinate on visual
smoothness alone. Slow initialization-dependent delivery geometry and
unqualified sampling convergence remain separate limitations.

Verification: Ruff passed; exact source point/CI arrays were checked, raw
counts matched, weight normalization and per-bin ESS were independently
recomputed, and all source hashes remained unchanged. The generated full
comparison figure was visually inspected for readable symbols, labels and
unclipped full coverage. No production code changed; code coverage was not
measured for this plot-only artifact. `acceptance.json` pins all sources,
including the existing same-pool full overlap figure. No older confidence
interval was attached to a newer point profile.

Rollback consists only of withdrawing these uniquely dated new publications;
all historical primary profiles, intervals and overlap files remain intact.
