# Nyl12 lead aliases and accepted Amber structures

Observed UTC: 2026-11-30T19:27:25.139116+00:00. Static review; original IDs and directories remain authoritative.

`v` counts allowed mutable positions per 328-residue precursor, not the number changed.
`T9` means canonical 221–229; `var` permits variation; `fix` protects positions.
Canonical 230–234 remain protected in every profile. L235var permits 235 variation.
Every sampled candidate here retained L235. These are broad redesign masks, not tail-only mutants.

| Original | Immutable alias | Profile | Mutable | Substitutions vs WT | Parent |
| --- | --- | --- | ---: | ---: | --- |
| tail_11 | N12-v227-T9fix-L235fix-11 | control101 | 227 | 100 | later_shoulder_provisional |
| tail_28 | N12-v228-T9fix-L235var-28 | L235_only | 228 | 103 | maximum_bin_primary_01 |
| tail_43 | N12-v237-T9var-L235var-43 | combined | 237 | 111 | later_shoulder_provisional |
| tail_44 | N12-v237-T9var-L235var-44 | combined | 237 | 117 | later_shoulder_provisional |

Tail11 has zero changes at 221–229; tail28 also has zero, despite L235 release.
Tail43/44 have six/seven changes at 221–229, respectively. L235 remains WT in both.

Open this folder in PyMOL and run `@inspect_leads.pml`, or use `run /absolute/path/inspect_leads.py`.
Only six accepted relaxed biological models load: WT, d11 and d28, each prediction seed 03/04.
Objects start disabled except WT seed03; use Scene buttons to compare the same AE pocket.
Scene names combine the immutable alias and seed suffix. All coordinates and true biological
numbering are retained: alpha A–D 1–232; beta E–H 233–328; physical AE/BF/CG/DH pairs.
The shared protein-landmark camera is taken from WT03; all objects receive one display-only
rigid protein CA alignment to WT03, with Phe113/Asn186 excluded. No ligand fitting occurs.
White background, cyan protein C/orange substrate C, blue N/red O, valence disabled.
The focused opening shows pocket sticks and labels, with cartoons hidden; all atoms remain loaded.

JSON is authoritative and sequence-free; structures necessarily encode sequence. Native confidence
is not reinterpreted after Amber. All six satisfy force/chemistry checks and 4/4 positive A/B sites;
this does not establish MD stability, activity, or improved barriers.

The full original paths and checksums are in `aliases_and_paths.json`:

**WT_seed_2026113003**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/WT_seed_2026113003/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/WT_seed_2026113003/postprocess/canonical_before_after/WT_seed_2026113003_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release02/amber/WT_seed_2026113003/amber/relaxation/relaxed.pdb`

**WT_seed_2026113004**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/WT_seed_2026113004/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/WT_seed_2026113004/postprocess/canonical_before_after/WT_seed_2026113004_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release02/amber/WT_seed_2026113004/amber/relaxation/relaxed.pdb`

**tail_11_seed_2026113003**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/tail_11_seed_2026113003/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/tail_11_seed_2026113003/postprocess/canonical_before_after/tail_11_seed_2026113003_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release04/amber_cases/tail_11_seed_2026113003/amber/relaxation/relaxed.pdb`

**tail_11_seed_2026113004**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/tail_11_seed_2026113004/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/tail_11_seed_2026113004/postprocess/canonical_before_after/tail_11_seed_2026113004_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release04/amber_cases/tail_11_seed_2026113004/amber/relaxation/relaxed.pdb`

**tail_28_seed_2026113003**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/tail_28_seed_2026113003/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/tail_28_seed_2026113003/postprocess/canonical_before_after/tail_28_seed_2026113003_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release04/amber_cases/tail_28_seed_2026113003/amber/relaxation/relaxed.pdb`

**tail_28_seed_2026113004**
- Biological canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/metrics/inspection/tail_28_seed_2026113004/after_biological_Thr233.pdb`
- Mature-local canonical: `/data/jpc/covalent-enzyme-design/analysis/design_review_20261130_afternoon/best10/amber/tail_28_seed_2026113004/postprocess/canonical_before_after/tail_28_seed_2026113004_after/canonical_mature_local.pdb`
- Original Amber endpoint: `/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release04/amber_cases/tail_28_seed_2026113004/amber/relaxation/relaxed.pdb`
