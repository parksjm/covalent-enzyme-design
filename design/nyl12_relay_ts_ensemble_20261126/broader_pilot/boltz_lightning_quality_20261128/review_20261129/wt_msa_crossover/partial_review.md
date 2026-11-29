# WT same-MSA crossover milestone

With identical saved server MSAs, Lightning inference appears comparable to upstream for these two WT seeds. This implicates the native MSA workflow as the likely major source of the original difference; no coordinate identity or powered equivalence is claimed. Native LOCAL workflow remains unqualified pending pairing diagnosis.

Completed 2/4; pending: 2026112801_upstream_with_local_msa, 2026112802_upstream_with_local_msa.

|Crossover|Seed|Physical pass|AB baseline→new|Max confidence scalar delta|All48 max distance delta Å|All48 max phi delta °|
|---|---|---|---|---:|---:|---:|
|lightning_with_server_msa|2026112801|True|0→0|0.000938|0.000077|0.001951|
|lightning_with_server_msa|2026112802|True|2→2|0.001017|0.000143|0.017688|

|Crossover|Seed|Site|Tier baseline→new|Protein-aligned ipSAE2 baseline→new|Δ ipSAE2|
|---|---|---|---|---|---:|
|lightning_with_server_msa|2026112801|AE|unassigned→unassigned|0.032239→0.032203|-0.000036|
|lightning_with_server_msa|2026112801|BF|unassigned→unassigned|0.020345→0.020333|-0.000012|
|lightning_with_server_msa|2026112801|CG|unassigned→unassigned|0.016928→0.016920|-0.000008|
|lightning_with_server_msa|2026112801|DH|unassigned→unassigned|0.024966→0.024994|+0.000028|
|lightning_with_server_msa|2026112802|AE|B→B|0.055181→0.055148|-0.000033|
|lightning_with_server_msa|2026112802|BF|unassigned→unassigned|0.036935→0.036930|-0.000005|
|lightning_with_server_msa|2026112802|CG|B→B|0.031715→0.031701|-0.000014|
|lightning_with_server_msa|2026112802|DH|unassigned→unassigned|0.045258→0.045271|+0.000013|

WT only, two seeds; four correlated sites are not independent replicates. No activity cutoff or validation.

Geometry, both directional scores, exact native amide assignments and raw artifact hashes are preserved in matching JSON. The original twelve-model reports and canonical publication remain unchanged.
