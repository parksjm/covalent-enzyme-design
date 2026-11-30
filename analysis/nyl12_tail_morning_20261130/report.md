# Tail pilot morning numerical report

Observed 2026-11-30T13:26:50.620201+00:00. Frozen source releases retained.

91/98 native predictions completed: 45 designs plus WT; 44 designs plus WT have both seeds. 90 passed native QC; tail_08/3004 failed four backbone-bond checks. 39 accepted Amber models: 19 designs plus WT, with 18 designs plus WT having both seeds. All 39 satisfy force, chemistry and endpoint assembly checks.

|Arm|Native complete|Native A/B sites|Amber models|After A/B sites|After all-four models|
|---|---:|---:|---:|---:|---:|
|WT|2/2|3|2|8|2|
|L235_only|24/24|5|12|14|3|
|combined|24/24|7|10|14|2|
|control101|21/24|4|7|4|1|
|tail_only|20/24|5|8|8|2|

## Representative matched controls

Seed suffixes 03/04 are 2026113003/2026113004. RMSD uses the fixed physical pairing, N/CA/C/O over all 1312 residues; parent order is maximum-bin, earlier shoulder, later shoulder. Confidence is original native prediction only.

|Candidate|Seed|Native→Amber A/B|Native mean protomer ipSAE2|Native backbone RMSD to all3 parents Å|Amber backbone RMSD to all3 parents Å|
|---|---|---:|---:|---|---|
|WT|03|3→4|0.02945|2.483/2.482/2.479|2.482/2.481/2.478|
|WT|04|0→4|0.03398|2.554/2.553/2.549|2.593/2.591/2.587|
|tail_43|03|3→3|0.01616|1.908/1.908/1.905|1.858/1.859/1.856|
|tail_43|04|0→4|0.01961|2.044/2.043/2.038|2.045/2.045/2.040|
|tail_44|03|0→4|0.02095|2.285/2.282/2.284|2.316/2.314/2.316|
|tail_44|04|0→3|0.02157|2.092/2.089/2.090|2.078/2.075/2.076|
|tail_20|03|4→4|0.01505|2.905/2.901/2.897|2.896/2.893/2.888|
|tail_20|04|0→0|0.01414|2.873/2.870/2.865|2.864/2.860/2.856|
|tail_31|03|1→4|0.01776|2.223/2.222/2.220|2.210/2.208/2.208|
|tail_31|04|0→2|0.01938|2.393/2.392/2.389|2.375/2.375/2.372|
|tail_07|03|0→0|0.01764|2.512/2.511/2.508|2.519/2.519/2.516|
|tail_07|04|1→4|0.01934|2.334/2.334/2.333|2.436/2.437/2.437|

## Interpretation and incomplete work

tail_43 and tail_44 are the best two-seed geometric leads among completed design pairs (3/4 and 4/3 sites). They have lower protein backbone RMSD to every TS parent than WT; their native ligand confidence is weaker. No completed design matches WT’s two-seed 4/4 geometry. tail_20 is strongly seed-sensitive (4/0). These are structural prioritization signals, not activity, affinity, maturation or barrier evidence.

Native gate assigns at most one ligand per physical site under positive-phi Tier A/B; unassigned nearest-d1 rows are explicitly diagnostic. All 48 ligand×site×amide rows are retained per structure. Substrate 1+3 versus 2+2 register is a hypothesis, not measured product identity.

The four arms differ in sampled genotypes and common-context visibility. They are not matched residue substitutions; the incomplete, unequal relaxation subset does not establish a causal tail benefit. All 24 L235-enabled genotypes retained Leu235, so this pilot tested no L235 substitutions.

Seven prediction slots lack native receipts at cutoff (tail_12/3004, tail_06/both, tail_24/both, tail_18/both). They are downstream failed dependency gates, not seven observed predictor engine crashes. Forty-seven preparation and scoring stage failures are declared deadline Timeouts. Four cases remain resource/dependency states in the final controller snapshot; no automatic final collector was launched. The frozen final collector expects a terminal case manifest, which was never produced at budget termination.

Exact bounded repair used here: preserve the stopped source release, read all 98 state entries and original receipts, render all 91 native assessments, extract 39 accepted Amber pairs, reuse their native ipSAE2 receipts, and run the frozen canonical all-parent comparison into this new directory. No prediction, minimization, MD or reaction-path job was launched. Further missing confidence or Amber completion requires a newly scoped continuation, not relabeling missing work as completed.

Checks: 98 case identities, 91×4 native rows plus 39×4 Amber rows, 39×2×48 Amber amide rows, 39×2×3 parent comparisons; all accepted pairs force/chemistry/assembly true. Ruff passes. No production code changed; code coverage was not measured.

## Site assignments and native ipSAE2 detail

A/B strings follow physical AE,BF,CG,DH; U means unassigned, with nearest-d1 diagnostic retained in CSV.

|Candidate|Seed|Native tiers|Amber tiers|
|---|---|---|---|
|WT|03|U,B,B,B|A,A,A,A|
|WT|04|U,U,U,U|B,A,A,A|
|tail_43|03|B,B,B,U|B,A,U,A|
|tail_43|04|U,U,U,U|B,A,B,A|
|tail_44|03|U,U,U,U|A,B,B,B|
|tail_44|04|U,U,U,U|U,B,B,A|

Failures in relaxed leads:
- tail_43_seed_2026113003, CG: d1=3.070, d2=2.942, d3=4.097 Å; BD=91.60°, phi=96.50°. Tier B failure: d3.
- tail_44_seed_2026113004, AE: d1=3.108, d2=3.779, d3=3.101 Å; BD=68.35°, phi=68.85°. Tier B failure: BD.

Native ipSAE2 here is the protein-aligned directional score for the physically paired alpha+beta protomer against the ligand selected at that canonical site. It is ipsae12 when protein is chain-set 1 and ipsae21 otherwise; both raw directions are preserved. All reported rows use protein as chain-set 1. Site-specific ligand identities follow native physical mapping (tail43 seed03 swaps J/K across BF/CG), not alphabetical ligand assignment. No confidence is inferred from Amber coordinates.

|Candidate|8 site×seed scores mean|Median|Range|Matched-site mean difference from WT|
|---|---:|---:|---|---:|
|WT|0.03171|0.03015|0.02255–0.04616|+0.00000|
|tail_43|0.01788|0.01823|0.01130–0.02283|-0.01383|
|tail_44|0.02126|0.02109|0.01755–0.02559|-0.01046|

## Catalytic heavy-atom RMSD after Amber

Each physical site includes all 51 heavy atoms of Phe113, Lys156, Asn186, Thr233, Asp272 and Asp274. Global-fit RMSD uses the common proper-rotation fit of all 5,248 backbone N/CA/C/O atoms over all eight chains (1,312 residues). Local-fit RMSD independently superposes the 51 catalytic atoms per site. Both columns account for Phe ring and Asp oxygen name symmetry; Asn O/N are never swapped. Values in Å follow AE,BF,CG,DH. Protein-only comparisons do not establish transition-state compatibility.

|Model|Seed|Parent|Global-fit catalytic RMSD, AE/BF/CG/DH|Independent local-fit RMSD, AE/BF/CG/DH|
|---|---|---|---|---|
|WT|03|maximum|0.855, 1.237, 1.567, 1.419|0.684, 1.117, 1.361, 1.278|
|WT|03|earlier|0.967, 1.237, 1.564, 1.420|0.776, 1.117, 1.361, 1.278|
|WT|03|later|0.860, 1.240, 1.568, 1.418|0.683, 1.117, 1.361, 1.278|
|WT|04|maximum|0.739, 1.234, 1.493, 1.331|0.523, 1.043, 1.288, 1.254|
|WT|04|earlier|0.832, 1.235, 1.490, 1.331|0.567, 1.043, 1.288, 1.254|
|WT|04|later|0.806, 1.236, 1.495, 1.330|0.632, 1.043, 1.288, 1.254|
|tail_43|03|maximum|1.087, 1.233, 1.375, 1.277|0.663, 0.964, 1.172, 1.098|
|tail_43|03|earlier|1.264, 1.233, 1.376, 1.278|0.749, 0.964, 1.172, 1.098|
|tail_43|03|later|1.108, 1.228, 1.378, 1.276|0.690, 0.964, 1.172, 1.098|
|tail_43|04|maximum|1.050, 1.439, 1.483, 1.329|0.676, 1.057, 1.387, 1.183|
|tail_43|04|earlier|1.190, 1.440, 1.484, 1.330|0.731, 1.057, 1.387, 1.183|
|tail_43|04|later|1.094, 1.437, 1.484, 1.329|0.701, 1.057, 1.387, 1.183|
|tail_44|03|maximum|0.916, 1.366, 1.464, 1.242|0.686, 1.090, 1.295, 1.103|
|tail_44|03|earlier|1.050, 1.366, 1.462, 1.242|0.692, 1.090, 1.295, 1.103|
|tail_44|03|later|1.056, 1.368, 1.465, 1.241|0.837, 1.090, 1.295, 1.103|
|tail_44|04|maximum|0.743, 1.323, 1.409, 1.225|0.620, 1.127, 1.247, 1.138|
|tail_44|04|earlier|0.862, 1.323, 1.407, 1.226|0.657, 1.127, 1.247, 1.138|
|tail_44|04|later|0.786, 1.326, 1.409, 1.224|0.653, 1.127, 1.247, 1.138|
