# Baseline confidence and matched-workflow design audit

The six current models use the existing installed LightningBoltz runtime, paired precursor-derived local MSAs and explicit step_scale 1.0. They are baseline evidence, not the proposed upstream-standard/server-MSA arm.

`model_confidence.csv/json` contains six models; `site_confidence.csv/json` contains all 24 physical sites; `native_chain_confidence.csv/json` contains native-chain pTM and atom-weighted pLDDT; `all_protein_ligand_pair_iptm.csv/json` contains all 192 directed protein/ligand pairs (both directions recorded). Full raw confidence and already-computed ipSAE2 profiles are retained in `raw_confidence_and_ipSAE2.json`.

CIF atom pLDDT uses 0–100 units (installed mmcif writer multiplies token pLDDT by 100); raw JSON complex_plddt is 0–1. Protein/ligand atom means are atom-weighted and differ from token-weighted complex scores. High protein-chain pTM does not establish substrate placement, catalytic utility, chemical validity or experimental activity. Protein–ligand pair ipTM remains directional. Nearest-d1 ligand selections on unassigned sites are explicitly diagnostic. Design 07 failed raw chemical QC, so ipSAE2 was not run and post-MM validity/pose metrics are N/A.

The two fresh-preprocessing diagnostic predictions also finished: WT actual seed 2026112802 passed chemistry, while design 07 actual seed 2026112801 failed chemistry. Their frozen postprocessing failed when the old comparator tried to read object-valued NPZ fields with allow_pickle=False. Prediction and QC evidence remain intact; no feature-equality or cache-causality claim follows from that failure. A separate CPU-only rescue extractor may compare decompressed member bytes without unpickling, preserving the failed jobs unchanged.

`matched_12_model_plan_DRAFT.json` proposes three sequences × two matched seeds × two workflows, with at most four optional crossover controls only if root approves. Server-query representation, precursor pairing, runtime defaults and all common settings require root review before any query or prediction. No MSA query, installation or new prediction was performed during this audit. Existing relay US and hydration work continue.

## Read-only comparator recovery

The separate CPU-only rescue is complete. Both WT02 and design 07 show zero changed actual feature-tensor hashes and zero changed decompressed NPZ member payloads versus staged predecessors. Object-valued fields were compared as serialized `.npy` bytes without unpickling; this does not assert semantic object equality. The original failed comparator jobs remain unchanged. See `fresh_preprocessing_diagnostics_summary.json` and `fresh_comparison_rescue/`. Three meaningful tests passed with 97% rescue-core coverage. Identical independently reconstructed features do not prove identical inference initial noise or identify the cause of bad coordinates.
