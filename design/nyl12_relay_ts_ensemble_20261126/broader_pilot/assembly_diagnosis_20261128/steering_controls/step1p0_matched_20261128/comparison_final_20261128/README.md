# Final matched WT / design 03 / design 07 comparison

All six native predictions completed with actual seeds 2026112801 and 2026112802 and explicit stock `--step_scale 1.0`. Internal source case IDs in some filenames are retained for byte-identical processed caches; actual seeds are verified against each command and receipt in `case_summary.json`.

| Candidate | Actual seed | Native chemistry | Post-MM chemistry | Final RMS | Positive-phi assigned A/B before → after | After assigned tiers |
| --- | --- | --- | --- | --- | --- | --- |
| WT | 2026112801 | pass | pass | 0.049982 | 2 → 3 | 2 A + 1 B |
| WT | 2026112802 | pass | pass | 0.044357 | 1 → 3 | 2 A + 1 B |
| 03 | 2026112801 | pass | pass | 0.047902 | 0 → 0 | none |
| 03 | 2026112802 | pass | pass | 0.049806 | 0 → 0 | none |
| 07 | 2026112801 | reject | N/A: no Amber | N/A | N/A | N/A |
| 07 | 2026112802 | reject | N/A: no Amber | N/A | N/A | N/A |

`four_site_comparison.json` is authoritative; CSV is a 24-row view, six cases × canonical sites AE/BF/CG/DH. Every row contains before/after projected phi, d1/d2/d3 and Bürgi–Dunitz angle. Positive A/B assignment is explicit. An unassigned site has `gate_assignment: null`; its closest-d1 amide among all 48 is shown only as a diagnostic, with its legacy diagnostic tier in a separate field. No nearest diagnostic tier is accepted. Design 07 after values are N/A because no Amber ran.

`07_native_chemistry_rejections.json` preserves reason counts, actual violating residue/atom examples, independently coordinate-recomputed backbone distances and full raw-CIF QC receipt paths. Both 07 outputs were rejected before Amber for numerous covalent/stereochemical violations. This is neither Amber failure nor evidence of biological inactivity. Their before metrics and protein-only chain assignments are diagnostic and do not establish chemical validity.

Both valid WT post-MM cases contain exactly two intrinsic positive-phi Tier A rows and one Tier B row among all 48, matching their three assigned sites. Both valid 03 cases contain zero intrinsic or assigned positive-phi A/B rows before and after. `all48_evidence.json` retains full metric rows; raw 07 diagnostic metrics are separate files. This bounded result does not establish significant activity enhancement, experimental inactivity, or a causal effect of step scale alone. No new predictions, minimizations, settings changes or shared-source edits were performed for this extraction.

## Input and software review

[The complete input files and exact commands](inputs_used/README.md) are retained
byte-for-byte. `--step_scale` is an [official CLI option](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md#options),
with default1.5 for Boltz-2. The current1.0 value is a matched sampling condition,
not a demonstrated general cure for malformed coordinates.

The installed package reports2.2.1 but comes from RomeroLab/lightning-boltz
`dev-test`, commit849ac3e77a4189ff8d8384da5f76dc10f010115e. Its metadata predates
these campaigns; the fork is not shown to be new or causal. Independent Gemmi
reading confirms severe defects in raw design07 outputs, before Amber.
See [software-source evidence and limitations](software_provenance.json) and
[independent geometry review](native_defect_review/independent_review.json).

Two separate [fresh-processing controls](fresh_processing_control/README.md)
started at22:12EST on28November: one WT and one rejected07 case, with unchanged
inputs/options/seeds and fresh output directories. Scripts perform automatic
chemical QC and feature/structure comparison; they run no Amber or MD. Fresh
preprocessing can consume RNG, so changed output alone cannot establish cache
corruption. The matched24-site comparison above remains fixed.
