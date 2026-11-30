Observed UTC: 2026-11-30T19:28:46.280851+00:00

Old51 controller remains waiting; 75/98 total endpoints accepted (39 originally adopted).
Control18: queued_behind_old51; completed control canary is available separately. Core314 upstream failed true native chemical QC; downstream waits.
Core full_01/2026113003: predictor/dispatcher exit0; ASN A232 C–O 0.715113903 Å outside [0.8,2.0] Å. Raw output preserved; no retry or altered options.

| Candidate | Accepted seeds | A/B sites across four sites, seed3003/3004 |
| --- | ---: | --- |
| WT | 2 | 4, 4 |
| tail_11 | 2 | 4, 4 |
| tail_28 | 2 | 4, 4 |
| tail_43 | 2 | 3, 4 |
| tail_44 | 2 | 4, 3 |

Tables retain signed assigned-site distances/angles, all-parent native/Amber RMSD, four alpha/beta and six interprotomer native protein-only confidence with matched WT deltas.
Best10 actual all-parent RMSD/native-interface reporting completed at 19:27:44 UTC with exit0 and all ten endpoints accepted. Native confidence is not post-Amber confidence. Interprotomer labels are permutation-sensitive. ipTM grouped values are constituent chain-pair means.
Tail_11 and tail_28 match WT at four of four A/B sites in both seeds; this is a geometric tie, with no activity or affinity improvement claim. Tail changes also require experimental maturation checks.
One CPU-only numerical report ran; no molecular simulation/prediction jobs launched, stopped or modified. No new sequence data exported. Sources and hashes are in summary.json.

| Candidate | Alpha→beta ipSAE2 | Beta→alpha ipSAE2 | Intra ipTM 12/21 | Inter ipSAE2 12/21 |
| --- | ---: | ---: | --- | --- |
| WT | 0.1184 | 0.2794 | 0.7495/0.7586 | 0.1015/0.1009 |
| tail_11 | 0.0374 | 0.0819 | 0.6981/0.6986 | 0.2183/0.2162 |
| tail_28 | 0.0915 | 0.2428 | 0.7364/0.7519 | 0.2498/0.2502 |
| tail_43 | 0.0443 | 0.1065 | 0.7034/0.7087 | 0.1620/0.1626 |
| tail_44 | 0.0588 | 0.1456 | 0.7104/0.7194 | 0.1869/0.1900 |

All three source-parent proper-rotation/permutation backbone RMSDs are retained in CSV. Below: mean over matched seeds to maximum_bin_primary_01 (Å).

| Candidate | Native RMSD | Amber RMSD |
| --- | ---: | ---: |
| WT | 2.518 | 2.531 |
| tail_11 | 2.398 | 2.360 |
| tail_28 | 2.803 | 2.826 |
| tail_43 | 1.973 | 1.938 |
| tail_44 | 2.183 | 2.183 |
