# Native Boltz stability audit

Boltz-2 uses **step_scale=1.5**, whereas 1.638 belongs to Boltz-1. Verified historical executed commands use potentials and omit any step-scale override. Local installed sources and receipts are hashed in `audit.json`.

If bounded MM repair fails, a single isolated WT02 retry at `--step_scale 1.0` is a physically motivated diagnostic while keeping potentials, no-kernels, seed, inputs, recycles, 200 steps and one sample fixed. The native diffusion update extrapolates at scale 1.5; at the final almost-zero-noise step scale 1 approaches the denoiser prediction. Whether extrapolation caused these defects remains unproven. Lower scale also changes sampling diversity, so this is not a silent production substitution.

Require raw covalent/clash/stereochemistry and assembly checks before Amber, followed by the existing positive-phi chemical gate and separate process/scientific acceptance. A successful diagnostic requires matched WT/design validation before comparisons. No software was changed and no jobs launched. Historical `redesigner-agent` was not found at the assumed nested or sibling paths; verified actual ESM command evidence was used instead.
