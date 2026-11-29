# WT native-geometry repair and matched design continuation

The WT seed2026112802 minimizer failure originated in its raw Boltz structure,
including malformed covalent geometry and stereochemistry. Canonicalization and
LEaP preserved those coordinates. WT seed01 and the crystal reference pass the
new checks. Original models, SPFP failure and the rejected20-cycle DPFP probe
are retained; no failed endpoint is an accepted optimized model.

- [Stage/contact diagnosis](diagnosis/README.md), [chirality audit](diagnosis/chirality_diagnosis.json).
- [Strict native/endpoint validator](diagnosis/native_chemistry_gate.py) and its24tests (97.25% coverage).
- [Installed Boltz stability audit](native_stability/README.md): defaultscale1.5; explicitly declared1.0control lies within documented1–2range. A causal attribution to a particular physicality update is unproven.
- [Bounded precision diagnostic](execution/gpu_double_sd20_diagnostic/diagnostic_outcome.json): numerical advancement, no chemical repair.
- [Native retry source release](execution/native_retry_step_scale1p0/native_release_manifest.json): two fixed WT seeds, unchanged inputs/features/weights; explicitphysicality +step_scale1.0.
- [Automatic downstream release](execution/native_retry_step_scale1p0/workflow/workflow_release_manifest.json): strictnativeQC → originalmatchedAmber → endpointchemistry/force/positive-phi checks → existingdesign03/07 at the same two seeds and1.0scale. A rejectedgate blocks progression without additional seeds or methods.

Both native retries and the five followthrough/conditional controllers run in
persistent Violet tmux sessions. Their receipts are authoritative for evolving
state; launch does not establish native or force acceptance. DGX was not used:
Violet GPUs0/1 were idle with validated local runtimes, and the fresh explicit-key
DGX SSH check was refused. No active relay US source/input was changed.

Cached source-case basenames are retained to preserve native processed-record IDs.
The explicit native `--seed`, actual-seed enclosing directory and receipt fields
identify each new draw; an old seed embedded in an input basename is not its RNG.

## Native controls and path-open correction

Both1.0WT predictions completed successfully and passed strict native chemistry.
Their first downstream Amber attempts failed before any step because absolute
MDIN arguments were275characters and were truncated at256by PMEMD. Those failed
attempts remain immutable. Recovery reuses their already-prepared systems with
short cwd-relative engine filenames; no additional Boltz/LEaP run or method
change is required. Scientific force/endpoint acceptance is still separate.

## Accepted recovery and current campaign, 21:19 EST

Both WT controls pass native and post-MM chemistry; RMS forces are0.049982 and
0.044357 kcal mol⁻¹ Å⁻¹. Each has two positive-phi Tier A sites and one Tier B
site. Design03 is running for both matched seeds on Violet GPUs0/1; design07
follows automatically. See [current accepted checkpoint](../step1p0_matched_20261128/root_acceptance_checkpoint.json).
The85focused runtime/validation tests passed with80–100%measured core coverage.
Operational diagnostic-extractor coverage was not measured; those scripts were
executed against actual positive/negative control structures. Relay US continues.
