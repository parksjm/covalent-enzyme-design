# Initialization and transient sensitivity

Three predeclared full-MBAR diagnostics completed with connected overlap.
The original hard/BGP profiles were reproduced exactly before any new fit.

| Diagnostic | States | Observations | Change at hard s=0.6875 (kcal/mol) |
| --- | ---: | ---: | ---: |
| Omit two original-start supplemental histories | 120 | 134,200 | +0.230199 |
| Omit two late-start supplemental histories | 120 | 134,200 | −0.147586 |
| Omit original A026/A028 production through 35 ps | 122 | 134,000 | +0.111926 |

Early and mid-path local contrasts change by no more than 0.00375 kcal/mol.
The hard local maximum near 0.55 remains positive, while the corresponding
fixed BGP contrast remains negative. These particular initialization and
transient perturbations do not explain the jagged feature; this strengthens
the separate reference-path geometry diagnosis.

The observed hysteresis remains real. Connected overlap does not establish
mixing of hidden modes. The 35 ps cut is a postinspection stress test, not a
validated new equilibration protocol. No case is selected as best or promoted.
The old conditional confidence interval supplies a scale of comparison only,
not a formal hypothesis test between these different datasets.

`summary.json` and each case's `selection.json`, `result.json` and weights
retain exact scientific evidence. Ten selection-guard tests passed with 100%
coverage of the selector; Ruff passed. The execution wrapper's coverage is
retained separately. No MD or bootstrap was repeated for this diagnostic.
