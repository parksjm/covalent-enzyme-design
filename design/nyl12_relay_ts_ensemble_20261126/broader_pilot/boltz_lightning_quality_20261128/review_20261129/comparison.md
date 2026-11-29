# Matched native predictor review — 29 November 2026

Lightning usable for bounded native structural screening under this exact qualified protocol. Two seeds do not establish pose reproducibility or noninferiority. Neither design has positive-phi Tier A/B; no design activity ranking justified. Independent identical-MSA crossover needed for causal attribution.

All 12 predictions and scoring cases completed; all 12 pass native chemical, stereochemical, assembly and clash gates. There are no native Tier A sites. WT seed 2026112802 has upstream B/none/B/none and Lightning B/B/B/B; the other ten models have none at all four sites.

|Candidate|Seed|Arm|Confidence|ipTM|Ligand ipTM|Protein pLDDT|PA6 pLDDT|A/E|B/F|C/G|D/H|
|---|---|---|---:|---:|---:|---:|---:|---|---|---|---|
|WT|2026112801|upstream_server|0.693|0.641|0.537|74.3|27.2|none|none|none|none|
|WT|2026112801|lightning_local|0.715|0.662|0.596|76.3|33.0|none|none|none|none|
|relay_prot101_03|2026112801|upstream_server|0.709|0.636|0.532|76.5|28.2|none|none|none|none|
|relay_prot101_03|2026112801|lightning_local|0.717|0.620|0.486|79.0|19.8|none|none|none|none|
|relay_prot101_07|2026112801|upstream_server|0.693|0.646|0.547|74.3|25.5|none|none|none|none|
|relay_prot101_07|2026112801|lightning_local|0.716|0.654|0.528|77.6|23.3|none|none|none|none|
|WT|2026112802|upstream_server|0.713|0.691|0.654|75.0|34.1|B|none|B|none|
|WT|2026112802|lightning_local|0.710|0.650|0.570|76.0|31.6|B|B|B|B|
|relay_prot101_03|2026112802|upstream_server|0.715|0.648|0.546|76.8|30.2|none|none|none|none|
|relay_prot101_03|2026112802|lightning_local|0.719|0.629|0.495|78.9|19.9|none|none|none|none|
|relay_prot101_07|2026112802|upstream_server|0.695|0.660|0.571|74.7|20.5|none|none|none|none|
|relay_prot101_07|2026112802|lightning_local|0.710|0.647|0.514|77.3|19.2|none|none|none|none|

Protein-aligned native physical-protomer ipSAE2 (AE/BF/CG/DH):

|Candidate|Seed|Arm|AE|BF|CG|DH|
|---|---|---|---:|---:|---:|---:|
|WT|2026112801|upstream_server|0.03224|0.02034|0.01693|0.02497|
|WT|2026112801|lightning_local|0.03202|0.02252|0.02031|0.02442|
|relay_prot101_03|2026112801|upstream_server|0.02211|0.01670|0.01462|0.01996|
|relay_prot101_03|2026112801|lightning_local|0.01571|0.01388|0.01243|0.01573|
|relay_prot101_07|2026112801|upstream_server|0.02771|0.01992|0.01691|0.02209|
|relay_prot101_07|2026112801|lightning_local|0.01959|0.01743|0.01499|0.01852|
|WT|2026112802|upstream_server|0.05518|0.03694|0.03172|0.04526|
|WT|2026112802|lightning_local|0.02707|0.02027|0.01720|0.02085|
|relay_prot101_03|2026112802|upstream_server|0.02430|0.01863|0.01614|0.02246|
|relay_prot101_03|2026112802|lightning_local|0.01669|0.01420|0.01173|0.01632|
|relay_prot101_07|2026112802|upstream_server|0.02971|0.02305|0.01986|0.02578|
|relay_prot101_07|2026112802|lightning_local|0.01907|0.01608|0.01250|0.01741|

Mean inference wall seconds: upstream 535.82; Lightning 499.66. Local MSA batch 178.34 s for all three sequences, reused across seeds; server native timing array is empty, so a matched MSA speed ratio is unavailable.

The local mature-chain MSA cache contains only the query as paired row for each target; server has thousands of paired rows. This is a major provider distinction, not evidence of implementation causality. Both retain the same explicit checkpoint, step scale 1.5, potentials, no_kernels, three recycles, 200 sampling steps, one sample and fresh preprocessing. Historical Pixi 849/precursor-MSA/step-1.0 results are excluded.

Chemical hard gates: 5240 backbone bond checks/model, Cα and Thr/Ile Cβ handedness against crystal, zero counted violations and zero interchain heavy pairs below 1 Å. Confidence did not determine physical acceptance.

All 576 possibilities (48/model: 4 ligands × 3 amides × 4 sites) remain in all_amide_site_pairs.json; sites.json retains each assigned amide or an explicitly unassigned nearest diagnostic, both ipSAE2 directions, maximum and raw n0/d0/contact fields. No fixed first-amide assumption. Native mapping/PAE/artifact hashes were reverified.

- No experimental bound PA6 reference or activity validation
- Four subunits are correlated copies, not independent replicates
- Runtime and MSA provider differ together; 43 transitive package differences retained
- PA6 pLDDT and whole-ligand ipSAE2 diagnostic only; no adopted Nyl12 cutoff
- No Amber; native chemical validity is separate from geometry/force/sampling convergence

Checks: additive aggregation assertions verify matrix size, unique amide/site census, all four ligand/site mappings, positive sign of assigned hits, exact native protocol flags, physical pairing, scoring direction and unchanged native hashes. No prediction, Amber, dependency or root-document changes. See evidence_sha256.json and retained tmux job records.

## Why the designs have no native Tier A/B sites

Nearest amides below are diagnostics only; all three registers and all four ligands were evaluated first. Tier B requires OG1–C ≤3.5 Å, both oxyanion-hole distances ≤4.0 Å, BD 85–125°, |phi| 60–125°, plus the explicit positive-phi and valid-amide requirements. These are pose filters, not activity tests.

|Candidate|Seed|Arm|OG1–C Å|BD °|phi °|Tier B failed criteria (site counts)|
|---|---|---|---|---|---|---|
|relay_prot101_03|2026112801|upstream_server|3.1–3.3|71.2–77.1|38.9–47.4|{'BD_outside85-125deg': 4, 'abs_phi_outside60-125deg': 4}|
|relay_prot101_03|2026112801|lightning_local|3.7–3.9|80.2–83.1|18.3–22.5|{'OG1-C>3.5A': 4, 'oxyhole_d2_or_d3>4.0A': 4, 'BD_outside85-125deg': 4, 'abs_phi_outside60-125deg': 4}|
|relay_prot101_03|2026112802|upstream_server|2.5–2.6|75.3–79.6|63.9–79.8|{'BD_outside85-125deg': 4}|
|relay_prot101_03|2026112802|lightning_local|3.4–3.5|71.6–77.5|22.1–29.5|{'OG1-C>3.5A': 2, 'oxyhole_d2_or_d3>4.0A': 3, 'BD_outside85-125deg': 4, 'abs_phi_outside60-125deg': 4}|
|relay_prot101_07|2026112801|upstream_server|2.9–3.1|56.8–64.8|44.0–83.3|{'oxyhole_d2_or_d3>4.0A': 4, 'BD_outside85-125deg': 4, 'abs_phi_outside60-125deg': 2}|
|relay_prot101_07|2026112801|lightning_local|3.9–4.3|82.4–87.4|7.5–13.7|{'OG1-C>3.5A': 4, 'oxyhole_d2_or_d3>4.0A': 4, 'BD_outside85-125deg': 2, 'abs_phi_outside60-125deg': 4}|
|relay_prot101_07|2026112802|upstream_server|8.4–8.7|94.8–97.5|-146.3–-143.7|{'OG1-C>3.5A': 4, 'oxyhole_d2_or_d3>4.0A': 4, 'abs_phi_outside60-125deg': 4, 'phi_not_positive': 4}|
|relay_prot101_07|2026112802|lightning_local|3.1–3.4|59.6–69.4|109.7–123.3|{'oxyhole_d2_or_d3>4.0A': 4, 'BD_outside85-125deg': 4}|

Positive phi alone does not establish a useful attack pose: Lightning design03/07 nearest phi is usually small positive while BD, attack distance and/or oxyanion-hole placement fail. The zero counts do not establish that either enzyme is inactive. Historical diagnostic runs use a different protocol.

## Native local MSA pairing audit

The wrapper invokes dedicated cf37 native compute_msa_colabfold_local_batched with greedy pairing, the inspected database, two threads and the recorded sensitivity. Logs show all three pairaln searches ran; there is no evidence of a wrapper switch disabling pairing. cf37 colabfold_local.py uses pair_env=False and filter=False for paired searches. Its _read_a3m_or_query substitutes query sequence when expected paired files are absent. TemporaryDirectory removed these raw A3Ms, so final query-only CSV rows cannot retrospectively distinguish an empty biological paired search from missing-file fallback. _write_query_db also writes lookup source-file IDs separately for each chain (idx); whether this affects MMseqs pairing needs an independent native-provider diagnostic before claiming a general limitation. The observed accepted cache has exactly one paired query row per entity, unlike server cache thousands. Do not silently repair the cache or attribute the confidence difference to Lightning inference.

Full replacement is not qualified. The released next diagnostic is WT only: both missing runtime × saved-MSA cells, two original seeds, same respective GPU, four fresh predictions total, same checkpoint and numerical options, no MSA requests, no Amber. Runtime/provider identities are explicit in crossover receipts.
