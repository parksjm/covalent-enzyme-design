# Conditional matched design03/07 continuation

Two persistent Violet workers are released: `nyl12_conditional_0307_gpu0_20261128`
and `nyl12_conditional_0307_gpu1_20261128`. They wait for both WT physical/force
checks and at least one retained positive-phi Tier A/B WT site. A rejected gate
records HOLD; there is no extra-seed search. Each worker runs design03 then07
with actual independent RNG seed 2026112801 or2026112802, respectively.

Input YAML basenames and internal processed-record identifiers remain those of
the cached source case (design03 includes `seed_20261126` in that basename).
They do not identify the new RNG draw. The enclosing `actual_seed_*` directory,
explicit native `--seed` argument and receipt `actual_seed` field identify it.
This preserves byte-identical input/features instead of corrupting cached IDs.

The released manifest pins scripts, cache inputs and environments. Fourteen
focused tests passed (conditional runner80%, adapter91% coverage); Ruff passed.
No new LigandMPNN sequence, MD campaign or RFD3 job is authorized by this queue.
Scientific QM/MM and relay-US workers continue independently.
