# Fresh preprocessing controls: pipeline/RNG diagnostic only

These two controls use the unmodified **installed LightningBoltz CLI**. “Stock” here does not mean an upstream-release installation. WT actual seed 2026112802 runs on Violet GPU 1; design 07 actual seed 2026112801 runs on GPU 0.

Each predictor command preserves its exact previous YAML path, sequences/MSAs, seed, checkpoint and flags (`step_scale=1.0`, potentials, no_kernels, 3 recycles, 200 steps, one sample). Only `--out_dir` changes to a new empty directory. No processed tensors, records, predictions or molecule files were copied into that directory. The shared model/CCD cache is the same existing cache.

Each persistent job retains prediction process status separately from strict chemical QC and then compares actual native feature tensors and processed structure arrays with its staged predecessor. Expected QC rejection is not prediction-process failure. No Amber/MD, new installation or shared-source change is authorized here. The completed matched WT/03/07 comparison remains unchanged.

`seed_everything(seed)` occurs in installed `boltz/main.py` at line 1367, before `process_inputs` at line 1469; no later explicit reseed was found before prediction. Fresh preprocessing may consume RNG. The same global seed therefore does not establish identical initial diffusion noise, and any changed result alone does not establish cache causality.

Verification: 7 focused tests passed; wrapper coverage 93%, comparator component coverage 63%, combined new-core coverage 82.5%. Comparator coverage is limited to real NumPy structure-array comparison and orchestration, with the native dataset loader mocked; actual feature loading occurs in the retained jobs using the existing Boltz environment.

After launch, one additional fixture-only test was added in a new file without changing frozen runtime sources: 8 tests now pass; wrapper coverage is 93% and comparator coverage 91%. The new fixture checks native dataset-directory wiring, seed/thread settings and exact tensor hashing; it does not replace the retained actual-runtime comparison. The frozen launch manifest retains the original prelaunch coverage figures.
