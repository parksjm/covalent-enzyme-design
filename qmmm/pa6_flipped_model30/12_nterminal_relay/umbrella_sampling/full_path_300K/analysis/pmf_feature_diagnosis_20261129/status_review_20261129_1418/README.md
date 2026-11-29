# Targeted 24-worker early diagnostic

Snapshot: 2026-11-29T19:18:18.229712+00:00

All 24 native engines live; accepted production: 0 ps. Five equilibration ps accepted per worker.
Restrained-coordinate agreement is target capture, not proof of independent mixing.

| History | qdel target | Last-ps qdel mean/range | Last-ps qact mean | HG1 owners |
|---|---:|---|---:|---|
| late_center1_before | 0.45 | 0.731 [0.521,0.856] | 0.743 | {'19929': 100} |
| late_center1_after | 0.45 | 0.753 [0.662,0.845] | 0.770 | {'19929': 100} |
| late_center2_before | 0.60 | 0.808 [0.640,0.978] | 0.629 | {'19929': 100} |
| late_center2_after | 0.60 | 0.816 [0.688,0.914] | 0.638 | {'19929': 100} |
| bridge_original_d_m265 | -2.65 | -2.617 [-2.807,-2.350] | 1.194 | {'13905': 100} |
| bridge_original_d_m240 | -2.40 | -2.372 [-2.496,-2.187] | 1.050 | {'13905': 100} |
| bridge_original_d_m215 | -2.15 | -2.105 [-2.318,-1.838] | 0.676 | {'13905': 97, '13916': 3} |
| bridge_original_d_m190 | -1.90 | -1.916 [-2.108,-1.699] | 0.727 | {'13905': 100} |
| bridge_original_d_m165 | -1.65 | -1.502 [-1.790,-1.189] | -0.336 | {'13905': 86, '13916': 14} |
| bridge_original_d_m140 | -1.40 | -1.321 [-1.482,-1.161] | 0.938 | {'13905': 100} |
| bridge_original_d_m115 | -1.15 | -1.169 [-1.355,-1.035] | 0.989 | {'13905': 100} |
| bridge_original_d_m090 | -0.90 | -0.961 [-1.138,-0.833] | 1.022 | {'13905': 100} |
| bridge_late_d_m265 | -2.65 | -2.693 [-2.818,-2.438] | 0.892 | {'13905': 100} |
| bridge_late_d_m240 | -2.40 | -2.475 [-2.701,-2.221] | 0.741 | {'13905': 100} |
| bridge_late_d_m215 | -2.15 | -2.155 [-2.273,-2.009] | 0.757 | {'13905': 100} |
| bridge_late_d_m190 | -1.90 | -1.682 [-1.806,-1.510] | -0.786 | {'13905': 67, '13916': 33} |
| bridge_late_d_m165 | -1.65 | -1.483 [-1.755,-1.275] | -0.832 | {'13905': 24, '13916': 76} |
| bridge_late_d_m140 | -1.40 | -1.261 [-1.438,-1.114] | -0.840 | {'13905': 6, '13916': 94} |
| bridge_late_d_m115 | -1.15 | -1.072 [-1.276,-0.934] | -1.060 | {'13905': 4, '13916': 96} |
| bridge_late_d_m090 | -0.90 | -0.857 [-1.063,-0.719] | -1.083 | {'13916': 100} |
| confined_center1_before | 0.35 | 0.483 [0.375,0.573] | 0.863 | {'19929': 100} |
| confined_center1_after | 0.35 | 0.517 [0.452,0.571] | 0.818 | {'19929': 100} |
| confined_center2_before | 0.50 | 0.593 [0.530,0.661] | 0.796 | {'19929': 100} |
| confined_center2_after | 0.50 | 0.615 [0.566,0.683] | 0.828 | {'19929': 100} |

Full unrestrained contact distributions, owner counts, opposite-start comparisons and source hashes: summary.json.
No PMF regeneration is eligible; fixed first 5ps production discard is unchanged.

Measured 1ps equilibration duration: 23.46–25.20min (median23.74). Conditional all-worker production milestones from 14:20EST: first5ps ~15:40–15:46EST; total10ps ~17:37–17:52EST; total15ps ~19:35–19:58EST. Assumes unchanged throughput, not convergence.

At bridge centers -1.90,-1.40,-1.15,-0.90A the last-ps unrestrained qact histogram intersection is zero. At -1.40/-1.15/-0.90A original-start HG1 remains on Nalpha throughout equilibration, whereas late-start HG1 is on OG1 in94/96/100% of equilibration observations. Both original Nterminal H atoms remain on Nalpha in all2400 frames. Restrained qdel response therefore has not removed initial-state chemical hysteresis.

Checks: Ruff lint/format pass; 24workers x100accepted-equil frames and source digests verified; exact executed source retained. No tests added for diagnostic plotting; coverage unmeasured.
