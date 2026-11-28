# Matched original-backbone geometry

active_site_comparison.csv contains all four physical sites before and after Amber. Selected rows use the saved one-to-one assignment after positive-phi Tier A/B eligibility; no new geometry thresholds are applied. Unassigned sites distinguish no eligible amide from a one-to-one ligand conflict. Nearest-d1 rows are separate diagnostics and may fail the pose gate.

all_amide_geometry.csv retains every measured site × ligand × amide row (48 per snapshot). Cases without completed MM results have explicit unavailable site placeholders and no fabricated geometry. They are excluded from measured-site and pose counts. Original failed evidence remains in the cohort. JSON is authoritative. Force convergence, pose acceptance and native-Thr similarity remain separate; these geometric proxies do not establish activity or barriers.
