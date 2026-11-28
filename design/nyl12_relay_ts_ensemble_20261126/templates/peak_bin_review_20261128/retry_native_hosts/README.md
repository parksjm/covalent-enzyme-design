# Coordinate-verified peak-bin and shoulder templates

Extraction and independent exported-restart checks completed with exit 0.
`lead_template_review_20261128.json` records the chemical-plausibility review.
These are provisional US TS-like candidates ready for design-input parser/
protection qualification. PES saddle and sampling convergence are unverified.

| Structure | s | OG1–C (Å) | Scissile C–N (Å) | HG1–Nalpha (Å) | HG1–Nleave (Å) |
|---|---:|---:|---:|---:|---:|
| maximum_bin_primary_01 | 0.687461 | 1.483 | 1.849 | 1.168 | 1.490 |
| maximum_bin_validation_02 | 0.695998 | 1.453 | 1.846 | 1.210 | 1.499 |
| maximum_bin_validation_03 | 0.688329 | 1.483 | 1.783 | 1.173 | 1.517 |
| earlier_shoulder_primary_04 | 0.420246 | 2.050 | 1.440 | 1.102 | 2.102 |

All three maximum-bin structures satisfy 0.675 ≤ s < 0.700. The shoulder was
selected separately; its probability mass could not displace peak samples.
All selected exports preserve full source coordinates/cell, source-frame/time,
proton inventory and three reaction-coordinate identities. No severe nonbonded
heavy contacts were detected by the stated audit. Original templates and failed
attempt evidence remain unchanged.

Peak geometries are consistent with C–N cleavage and N-terminal proton delivery
toward the leaving nitrogen. The shoulder has OG1–C≈2.05 Å: an earlier approach/
addition-like geometry, not a verified TI1 minimum. Each folder contains heavy/
protonated PDBs, an atom map and the exact full protonated restart. Authoritative
records: `selection.json`, `acceptance.json`, `selected_restart_verification.json`.
