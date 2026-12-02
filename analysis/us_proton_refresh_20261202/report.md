# Proton support refresh

Observed 2026-12-02T14:43:07.471846+00:00. All10histories completed15ps production; 10ps/200frames per history retained after once-only5ps production discard and separate5ps equilibration exclusion. Diagnostic histories remain excluded from PMFs.

|History|HG1 shared/deep counts|q_act median Å|q_del median Å|half q_act drift Å|
|---|---|---:|---:|---:|
|pair26_Nalpha|{'13905': 200}|1.086|-1.056|+0.044|
|pair26_Nleave|{'shared': 200}|-1.663|1.645|-0.180|
|pair26_OG|{'shared': 200}|-1.544|1.528|+0.263|
|pair27_Nalpha|{'13905': 200}|1.106|-0.991|+0.012|
|pair27_Nleave|{'shared': 178, '19929': 22}|-1.396|1.493|+0.014|
|pair27_OG|{'shared': 30, '13905': 170}|1.058|-0.940|+0.594|
|qact_minus03_Nalpha|{'13905': 200}|0.729|-0.763|+0.026|
|qact_minus03_OG|{'13905': 200}|0.726|-0.747|+0.005|
|qact_plus03_Nalpha|{'13905': 200}|0.872|-0.871|+0.002|
|qact_plus03_OG|{'13905': 200}|0.848|-0.859|-0.019|

All9realN/O-boundQM hydrogens evaluated with shared states explicit. Fixed0.2Å full3D histogram intersections and both descriptive halves are in direct_support.json. Native cache byte hashes were verified. No statistical fit, source-pinned release, sampling job or Hamiltonian changed.

The four new pilots all reach the same deep Nalpha basin, with zero retained frames within0.3Å of their actual−0.3/+0.3Å targets. High opposite-start intersections0.915/0.795 show convergence to that basin, not reversible proton mixing or a sampled midpoint bridge. Full inventory found one shared H2 nearest-owner flicker toward14559 in pair26_Nalpha; it is not deep transfer.

Newest DIRECT65ps remains hard extended-polyline, explicitly NOT BGP; its maximum51.399kcal/mol has15frames/ESS10.39. Newest relay204state BGP maximum26.243kcal/mol retains weakest-binESS3.76 and50.87% single-frame dominance. These projected maxima are not matched physical activation barriers. Matching relay204CI is running, with no published progress checkpoint/ETA; the old192CI must not be attached. Exact native plots, source hashes and process evidence are indexed in status.json and relay204_manifest.json.

Checks: native20cache hashes and complete directpublication manifest verified; 2000uncensoredframes analyzed; Ruffcheckpassed; codecoverage unmeasured. No production code or sources changed; fullpytestnotrun.
