# Frozen 146-history PMF opening-reference audit

Observation: 29 November 2026, approximately 18:50 EST. Authoritative numbers
and exact observation time are in `audit.json`; sources remain unchanged.

The full pool contains 143,200 retained observations. All 1,578 native CSV
hashes were reverified. Cached q values/order, unbiased weights, history IDs
and all 40 BGP bin masses match the frozen native point. The point remains
unconverged and has no current conditional CI. This audit changes no fitting,
path, bins, restraints, protonation, trajectories or selection policies.

The first true bounded-BGP cell, [0, 0.025), has 9,326 observations, weight
ESS 57.81 (not a temporal ESS), and maximum single-frame contribution 9.252%.
Its mass comes from main57 38.243%, boundary6 32.862%, activation-grid33
22.596%, and attack-tail 6.299%. Main activation window 001 alone supplies
26.875%. The first two extreme-hard-coordinate movie frames supply only
0.000164624% and 0.000140766% of first-cell MBAR mass, respectively.

All first-cell tracked HG1 remains on Thr OG1; both original N-terminal
hydrogens remain on Nalpha. Weighted distances are C–OG1 3.111 Å, C–N 1.364 Å,
O–HG1 0.984 Å, Nalpha–HG1 2.210 Å and substrate-N–HG1 3.376 Å. These establish
the retained-amide/protonated-Thr channel. They do not validate substrate
binding, oxyanion-hole engagement, attack angle or the required positive phi.
The existing `ES_contact` label is a topology/contact diagnostic, not a bound
ES basin definition. HG1 remains on OG1 throughout almost all mass below
BGP 0.30; C–OG1 mean reaches 3.842 Å in [0.275, 0.30).

Actual native restraints use q_acyl = r(C,N) − r(C,OG1), q_act = r(OG1,HG1)
− r(Nalpha,HG1), and delivery-chart q_del = r(Nalpha,HG1) − r(Nleave,HG1).
Two distance-difference restraints constrain neither carbonyl orientation,
projected phi, oxyanion-hole distances nor substrate-protein contact patterns.
They track HG1, not all interchangeable N-terminal hydrogen channels.
The inspected native inputs use nmropt=1, ntr=0, ibelly=1, a fixed movable
selection, DFTB3, and unchanged QM charge −2. Frozen exterior atoms do not
establish a bound local substrate pose. Exact actual restraints and input
paths are preserved in `native_restraint_evidence.json`.

The cheapest required structural check reads selected native atoms from
existing NetCDF frames, without any engine launch or coordinate relaxation.
`first_bgp_bin_native_map.csv` maps all 9,326 first-cell rows to their native
blocks and frame IDs. Every map entry was checked against its exact raw q and
frame ID in 225 CSVs. A 512-row weight-priority sample covers only 60.563% of
first-cell mass; 5,221 highest-weight rows are needed for 95%. Therefore full
first-cell extraction is preferred where source trajectories are available.
Report unavailable conditional mass explicitly and never extrapolate it.
`dominant_five_histories_top_five_rows.csv` preserves a minimal source audit.

The native CSVs and full-frame compact caches have reaction distances,
coordination diagnostics and proton owners, but no full-ensemble BD/phi/
oxyanion-hole/contact metrics.

The complementary native extraction subsequently measured **all 9,326 rows,
100% of first-cell mass**, including missing main57 trajectories read on
Azalea. `firstcell_geometry_weighted_complete.json` supersedes the retained
partial 61.757%-coverage geometry report. Three independently extracted native
distances agree with the raw full-frame cache within 0.00001 Å. First-cell
weighted means (10th–90th percentiles) are:

| Native metric | Mean | 10th–90th percentile |
| --- | ---: | ---: |
| C–OG1, Å | 3.1113 | 2.8489–3.3660 |
| O–Phe N, Å | 3.1346 | 2.9140–3.3773 |
| O–Asn ND2, Å | 3.1932 | 2.8617–3.5895 |
| BD, degrees | 117.8600 | 107.9070–127.5755 |
| Projected phi, degrees | 91.6879 | 81.7178–102.7272 |

Positive phi has 99.97353% of first-cell weight; both oxyanion-hole distances
are below 3.5 Å for 81.85557%, below 4 Å for 95.96156%, and both exceed 4 Å
for 0.16246%. BD lies between 90 and 130 degrees for 94.50090%. These are
descriptive geometric probes, **not new acceptance gates or frame filters**.
The reference cell is predominantly locally ES-like by the measured geometry;
the extreme opening movie poses do not represent its weighted population.
This does not establish a complete bound-state/contact ensemble, adequate
orthogonal equilibration, a resolved physical free-energy basin, or converged
sampling. The reported 26.714 kcal/mol maximum remains a first-cell-relative
PMF height, not a validated activation barrier from an equilibrated ES basin.

Verification: `audit.py` passes Ruff formatting and lint; executable data
assertions verified all raw hashes, cache parity, every first-cell native frame
map, full geometry coverage and native distance parity. No production source
was changed; test coverage was not measured for these derived audit scripts.
