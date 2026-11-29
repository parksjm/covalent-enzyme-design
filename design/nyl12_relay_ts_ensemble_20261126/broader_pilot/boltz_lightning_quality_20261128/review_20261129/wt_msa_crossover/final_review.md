# WT same-MSA crossover milestone

Identical saved server MSAs yield very close confidence, qualified directional ipSAE2 and native geometry for both WT seeds across runtimes. The reverse saved-local-MSA controls diverge: upstream/local produces B/A/B/B and none/B/none/none, versus Lightning/local none/none/none/none and B/B/B/B. Thus the forward result establishes a narrow server-MSA agreement, not general runtime equivalence or an MSA-only causal explanation. Local-provider/runtime/preprocessing/RNG interactions remain unresolved; the native LOCAL workflow is unqualified.

Completed 4/4; pending: none.

|Crossover|Seed|Physical pass|AB baseline→new|Max confidence scalar delta|All48 max distance delta Å|All48 max phi delta °|
|---|---|---|---|---:|---:|---:|
|lightning_with_server_msa|2026112801|True|0→0|0.000938|0.000077|0.001951|
|upstream_with_local_msa|2026112801|True|0→4|0.791842|4.436845|173.835946|
|lightning_with_server_msa|2026112802|True|2→2|0.001017|0.000143|0.017688|
|upstream_with_local_msa|2026112802|True|4→1|0.308969|1.206060|26.889097|

|Crossover|Seed|Site|Tier baseline→new|Protein-aligned ipSAE2 baseline→new|Δ ipSAE2|
|---|---|---|---|---|---:|
|lightning_with_server_msa|2026112801|AE|unassigned→unassigned|0.032239→0.032203|-0.000036|
|lightning_with_server_msa|2026112801|BF|unassigned→unassigned|0.020345→0.020333|-0.000012|
|lightning_with_server_msa|2026112801|CG|unassigned→unassigned|0.016928→0.016920|-0.000008|
|lightning_with_server_msa|2026112801|DH|unassigned→unassigned|0.024966→0.024994|+0.000028|
|upstream_with_local_msa|2026112801|AE|unassigned→B|0.032022→0.021732|-0.010290|
|upstream_with_local_msa|2026112801|BF|unassigned→A|0.022522→0.017831|-0.004691|
|upstream_with_local_msa|2026112801|CG|unassigned→B|0.020314→0.015613|-0.004701|
|upstream_with_local_msa|2026112801|DH|unassigned→B|0.024419→0.019818|-0.004601|
|lightning_with_server_msa|2026112802|AE|B→B|0.055181→0.055148|-0.000033|
|lightning_with_server_msa|2026112802|BF|unassigned→unassigned|0.036935→0.036930|-0.000005|
|lightning_with_server_msa|2026112802|CG|B→B|0.031715→0.031701|-0.000014|
|lightning_with_server_msa|2026112802|DH|unassigned→unassigned|0.045258→0.045271|+0.000013|
|upstream_with_local_msa|2026112802|AE|B→unassigned|0.027067→0.029309|+0.002242|
|upstream_with_local_msa|2026112802|BF|B→B|0.020268→0.021713|+0.001445|
|upstream_with_local_msa|2026112802|CG|B→unassigned|0.017199→0.019899|+0.002700|
|upstream_with_local_msa|2026112802|DH|B→unassigned|0.020847→0.024433|+0.003586|

WT only, two seeds; four correlated sites are not independent replicates. No activity cutoff or validation.

Geometry, both directional scores, exact native amide assignments and raw artifact hashes are preserved in matching JSON. The original twelve-model reports and canonical publication remain unchanged.

Saved processed MSA/structure NPZ payloads are audited; these are not actual inference-time featurizer tensors or saved diffusion RNG state. Serialized object-member equality is not semantic unpickling.

Both native CLIs call seed_everything before process_inputs. A shared seed integer does not prove the same later RNG state. Fresh preprocessing work, Python hash/order, MSA sampling/order or implementation paths may consume RNG differently. These are hypotheses requiring targeted feature/RNG evidence, not established explanations.
