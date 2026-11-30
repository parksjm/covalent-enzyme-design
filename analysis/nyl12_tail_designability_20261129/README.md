# Nyl12 tail contacts to PA6
Observed 2026-11-30T03:23:45.038397+00:00. Read-only audit; no mask changes, sequences or simulations launched.

Four complete L4 molecules mapped to AE/BF/CG/DH (Amber ligand residues1313–1316/1317–1320/1321–1324/1325–1328). All four protein copies match the exact328-aa WT sequence. Canonical221–232 is the mature alpha-chain C-terminal tail; cleavage is232|233;233 is beta Thr1,234 beta Thr2,235 beta Leu3.

Native WT replica01:100ns unrestrained300K production, ASP272/ASP274, all four beta Thr233 termini NH2 with OG1-HG1. Sampled every100ps:1000 chronological frames/site,4000 pooled site-frames. Native triclinic minimum-image distances were used. The four sites share one trajectory and are not independent replicas; sampling convergence and uncertainty were not assessed. Replica02 was not locally cached.

Binding diagnostic: Thr233 OG1 within4Å of ANY of the three internal PA6 amide carbonyl Cs, excluding terminal acid. This gives3130/4000 site-frames:AE982,BF176,CG994,DH978. This is not catalytic Tier acceptance. A stricter3.5Å version and exact per-site denominators are included in the tables.

|Canonical residue|Minimum Å|Contact≤3.5Å|Contact≤4Å|Contact≤5Å|Contact≤4Å given bound|
|---|---:|---:|---:|---:|---:|
|221|13.827|0.00%|0.00%|0.00%|0.00%|
|222|13.439|0.00%|0.00%|0.00%|0.00%|
|223|8.880|0.00%|0.00%|0.00%|0.00%|
|224|7.845|0.00%|0.00%|0.00%|0.00%|
|225|6.277|0.00%|0.00%|0.00%|0.00%|
|226|2.993|11.88%|50.90%|87.28%|42.56%|
|227|2.680|15.75%|51.55%|74.67%|48.21%|
|228|3.448|0.05%|0.78%|5.15%|0.00%|
|229|7.196|0.00%|0.00%|0.00%|0.00%|
|230|9.260|0.00%|0.00%|0.00%|0.00%|
|231|9.970|0.00%|0.00%|0.00%|0.00%|
|232|9.292|0.00%|0.00%|0.00%|0.00%|
|233|2.381|81.00%|98.92%|100.00%|100.00%|
|234|5.889|0.00%|0.00%|0.00%|0.00%|
|235|4.560|0.00%|0.00%|0.12%|0.00%|

F226 and W227 are persistent binding-contact positions. Sidechain≤4Å fractions are48.05% and50.80%; backbone fractions8.575% and1.775% (these can overlap in one frame). Their shortest observed contacts are2.993Å and2.680Å. No221–232 or235 contact is below2Å. W227 has explicit-H hydrogen-bond geometry in1.575% of all site-frames and1.725% of bound site-frames; F226 has0%. Hydrogen bonds use N/O donors with topology-bonded H, conservative oxygen-only acceptors, D–A≤3.5Å,H–A≤2.5Å and angle≥150°. Nitrogen acceptors were not inventoried.

These are normal-range contacts and do not establish occlusion, mutation lethality or activity. F226/W227 substitutions can alter substrate packing. P228 rare≤4Å contacts occur only outside the declared bound subset.230–232 remain relevant to maturation because of sequence adjacency; their lack of substrate contact does not establish mutational tolerance.235 seldom comes within5Å of PA6, and contact evidence alone does not establish its maturation tolerance.

Three exact TS parent inputs each contain one AE PA6 ligand, not four occupied sites. AE F226 minima3.19–3.76Å;W2273.36–3.93Å. W227 closest atoms are aromatic sidechain atoms in all three; F226 is sidechain in two and backboneO in the earlier shoulder. P2255.15–5.56Å;P2285.85–6.59Å;L2356.68–7.09Å. Other copies are explicitly labelled remote-to-single-AE-ligand, not occupancy replicas. The accepted Amber QM/MM reactant-like ES control has F2263.56Å(backboneO),W2273.84Å(sidechain),L2356.31Å. Its native source/acceptance are in matched_ES_provenance.json.

TS Thr233 OG1–scissileC distances below2Å describe the intended reactive adduct and must not be interpreted as nonbonded clashes. Exact atom identifiers, backbone/sidechain minima and all sampled rows are preserved.

Artifacts: final_tables/summary.json is the consolidated table index; final_tables/per_site.csv and pooled_four_sites.csv contain conditional H-bond/contact fractions. source_snapshot_retry02/run01/evidence.json retains input hashes, mtimes, topology mapping and scientific acceptance; static_contacts.csv,md_sampled_contacts.csv,contact_summary.csv and scissile_d1_geometry.csv retain full evidence. runtime.json records installed versions and lock hashes.

Verification:7 focused tests pass; contact_core test coverage95%; successful native source execution coverage95% (distinct from test coverage). Ruff passes. One initial attempt failed before MD iteration because ChainReader rejects a range index; the failed source/output/job are preserved under source_snapshot/ and job/. Retry02 uses an integer list and completed with exit0 in149seconds. register_audit.py is an unused superseded continuation prototype; all-three-amide analysis was integrated into retry02 to avoid a second trajectory pass. No new dependency, full test-suite run, commit, simulation modification, worker signal, or deletion.
