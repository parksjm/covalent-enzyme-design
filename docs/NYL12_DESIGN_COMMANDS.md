# Existing qualified Nyl12 design command

Observed 30 November 2026. The PI requested a hold on additional generation/native
predictions for review. Verified idle core dispatcher PID1741416 is stopped;
`analysis/nyl12_design_metrics_20261130/core_dispatch_hold.json` records identity,
unchanged budget and initial hold identity. `score_first_release_status.json`
records automatic resume only after qualified full90 native scores/master checks;
failure or watcher expiry leaves it held. Existing Amber/US engines continue.
These commands are provided for the PI to run; no sequences were generated
while preparing them. The example uses tail28's **L235_only** permission profile:
228 mutable positions per precursor, 100 protected positions; T9 (221–229) fixed,
L235 variable. Permission does not imply an actual mutation: tail28 retained L235.
The informative alias is `N12-v228-T9fix-L235var-28`.

Run from `/data/jpc/covalent-enzyme-design` on Violet after checking GPU0 availability:

```bash
run_dir=$(mktemp -d /data/jpc/covalent-enzyme-design/design/nyl12_manual_review_$(date -u +%Y%m%dT%H%M%SZ)_XXXXXX)
uv run python scripts/replay_nyl12_design_command.py \
  --template-command design/nyl12_tail_pilot_20261129/generation_run01/L235_only_maximum_bin_primary_01.command.json \
  --generation-manifest design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json \
  --output "$run_dir/native" --seed 2026113017 --samples 6 --execute
```

This exports the exact argv/environment/source hashes and runs six native draws.
Omit `--execute` for an export-only inspection without sampling.
Use a new `run_dir` for each invocation, including after an export-only check.
The qualified native runtime is `/data/jpc/code/LigandMPNN/.venv/bin/python`;
`uv` only invokes the small export/replay helper. The frozen native engine,
checkpoint `ligandmpnn_v_32_010_25.pt`, peak-bin TS parent PDB, all mutable alpha
**and beta** residue IDs, explicit four-copy symmetry groups/weights, fixed
side-chain and ligand context, zero-occupancy parsing, batch size1, temperature0.1,
and disabled side-chain packing are copied verbatim from the existing command.
Full environment overrides, including the frozen runtime-support `PYTHONPATH`,
come from the qualified generation manifest. No dependency installation is needed.

For the original 101-protected/227-mutable mask, replace `L235_only` in the template
filename with `control101`. This retains T9 and L235. Both profiles preserve M1,
113/156/186, 230–234, 272–276 and the profile's structural/interface protections.
The PDB is the existing full four-copy protein plus qualified ligand input;
this is native PDB input, not a Boltz prediction JSON. The JSON above is the
recorded native argv, so no speculative native JSON input flag is introduced.

Native sampling produces sequences only. It does not independently certify
protections, four-copy identity, precursor maturation or candidate promotion.
The historical release wrapper also performs those audits, but its frozen budget
and output destinations must not be reused for new runs. See the existing
`generation_run01/scientific_acceptance.json` and candidate receipts for qualified
historical results. No Boltz/Amber/MD jobs are launched by the helper.
