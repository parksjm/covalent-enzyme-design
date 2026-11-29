# Standard Boltz/server versus LightningBoltz/local qualification

## Question and current conclusion

**29 November results:** all 12 primary predictions and ipSAE2 scores finished,
with six of six physically valid models per workflow. There are no Tier A
sites. WT seed 2026112802 yields two versus four Tier B sites (standard/server versus
Lightning/local); all other models yield none. Design ipSAE2 is lower with
Lightning/local, and local paired MSAs contain only the query row. The complete
local workflow is therefore not yet a qualified replacement. Two completed
Lightning/server-MSA WT crossovers closely reproduce standard/server confidence
and site counts for those inputs. All four crossovers are now complete, and
the reverse local-MSA cases diverge despite identical saved alignment and
processed payloads. General equivalence is therefore unresolved; a bounded
feature/RNG audit follows without further predictions. See the
[29 November checkpoint](NYL12_UPDATE_20261129.md) for tables and limitations.

Can LightningBoltz with local MSAs replace standard upstream Boltz with
ColabFold-server MSAs for the Nyl12/PA6 design screen? **Not established yet.**
The existing six-model comparison is neither a standard/server baseline nor a
comparison of these two workflows. Its geometry and confidence remain useful
as explicitly labelled historical observations.

The primary comparison changes both inference implementation and MSA provider.
It assesses the complete workflows; it cannot identify which component caused
an observed difference. A small identical-MSA crossover is the next diagnostic
if the primary workflows disagree. Two matched seeds are a qualification pilot,
not a powered statistical demonstration of noninferiority or experimental
substrate-pose accuracy.

## Installation identities

| Runtime | Installation and source | Role |
| --- | --- | --- |
| Existing Pixi `boltz` | `/data/jpc/enzyme-substrate-modeling/.pixi/envs/boltz`; uv-pixi Git dependency, RomeroLab/lightning-boltz `dev-test`, commit `849ac3e77a4189ff8d8384da5f76dc10f010115e`; distribution reports 2.2.1 | Historical reference H only |
| Dedicated LightningBoltz | `/data/jpc/code/lboltz-env`; uv editable installation of `/data/jpc/code/lightning-boltz`, commit `cf37c3ee92398a43c43aa019df4e8e2bbaa26fa3` | Primary local workflow B |
| Official standard Boltz | Separate uv environment, pinned PyPI `boltz==2.2.1`; no reuse of either fork's installed inference package | Primary server workflow A; isolated installation/import/CLI preflight accepted |

`/data/jpc/code/boltz` contains model weights and molecule data, not an upstream
source checkout or executable environment. Neither the displayed package
version nor an executable named `boltz` establishes its implementation.
Installation/source manifests are retained in the campaign's
`installation_audit/` and isolated software preparation records.

Do not update a shared installation in place during qualification. Preserve
the existing editable checkout's local installer-script change. Check official
release and remote commits, then pin a separate candidate when an update has
a relevant, documented purpose. The latest stable PyPI release checked on
28 November is 2.2.1. Lightning remote main `b25d8ef` is one commit ahead of
the dedicated checkout: it updates README usage and `scripts/run_multigpu.sh`
to the existing `--use_colabfold_search` option. It does not change inference
source, so no inference update is required for this comparison. See the
retained remote-comparison manifest, [official package/releases](https://pypi.org/project/boltz/)
and [LightningBoltz source](https://github.com/RomeroLab/lightning-boltz).

## Released bounded comparison

The matrix is WT, `relay_prot101_03` and `relay_prot101_07`, actual prediction
seeds 2026112801/2026112802, and two workflows: **12 predictions**.

| Setting | A: standard Boltz/server | B: LightningBoltz/local |
| --- | --- | --- |
| Protein representation | Eight mature chains: four alpha 232 aa, four beta 96 aa | Identical |
| Substrate | Four unguided zwitterionic PA6 L4 molecules | Identical |
| MSA generation | Native standard `--use_msa_server`; `https://api.colabfold.com` | Native Lightning `--use_colabfold_search`; local ColabFold/MMseqs and `/data/boltz_db` |
| Sequence/structural guidance | No templates, contact restraints or substrate coordinates | Identical |
| Weights | Explicit shared Boltz-2 confidence checkpoint and SHA-256 | Identical |
| Sampling | Three recycles, 200 steps, one diffusion sample; explicit `step_scale=1.5` | Identical |
| Physicality/kernels | Explicit `--use_potentials --no_kernels` | Identical |
| Outputs | Native mmCIF, confidence JSON and full PAE | Identical |
| Hardware | Violet; paired arms for each seed use the same GPU | Identical |

The common default step scale of 1.5 is intentional. The historical 1.0 WT
rescue was an empirical diagnostic, not a general correction validated for all
sequences. It is not silently carried into the new standard-workflow baseline.
Software and dependency versions, effective CLI defaults and precision are
recorded; unavoidable differences remain explicit.

Use each provider's native mature-chain query construction and pairing. The
custom precursor-derived paired MSAs used in H are not silently substituted
into either primary arm. Record actual query sequences, provider, database
version/metadata, pairing, alignment depth, query coverage and pairing coherence.
Reuse an exact provider/query/settings alignment cache across prediction seeds;
never reuse preprocessed structure/features from another case. A cache name or
existing server archive alone is not proof of query identity. Runtime command
manifests distinguish MSA generation from prediction consuming cached alignments.

The installed Lightning CLI supports `--use_colabfold_search`; its README's
`--use_mmseqs_gpu` is not a supported option in this checkout. Verify executable
help rather than mixing instructions from different versions. For standard
server behavior see [official prediction documentation](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md).

## Quality assessment and advancement

1. Verify sequences, chain/ligand inventories, native backbone bonds,
   stereochemistry, assembly contacts and interchain clashes before relaxation.
   A malformed model is a prediction failure; Amber is not used to repair it.
2. Report native global pTM/ipTM, ligand ipTM, protein and ligand pLDDT,
   per-chain and pocket confidence, directed protein–ligand pair scores and PAE.
   Atom-weighted CIF pLDDT uses 0–100; native JSON scores may use 0–1.
   Run the already qualified ipSAE2 sidecar for both workflows, with fresh
   native coordinate/token/PAE mapping and physical protomer assignment.
   Retain both alignment directions; identify the protein-aligned ligand score
   explicitly rather than the maximum of the two directions. PA6 pLDDT is a
   diagnostic, **not a rejection criterion**. Do not rank designs from it alone.
3. Canonicalize without changing chemistry, validate the mapping and assess all
   48 amide/site possibilities. Report all four active sites with the approved
   positive-phi Tier A/B criteria. Do not force a particular amide, ligand or
   Amber residue 929 to be the reactive pose. Keep native and relaxed metrics
   separate. Apply identical later relaxation only to valid, comparable models.
4. Compare fold/interface geometry with the available mature Nyl12 crystal
   reference. There is no experimental bound-PA6 reference here: neither a
   confidence score nor a Tier A/B pass establishes absolute ligand accuracy.
5. Inspect paired workflow differences, chemical-failure rate, confidence,
   site reproducibility and geometry together. Prefer Lightning only after the
   comparison supports comparable quality; no software preference overrides a
   physical failure. If differences are consequential, isolate implementation
   from MSA effects using saved identical alignments before changing the design
   pipeline or ranking variants.

The PI emphasized on 28 November that PA6 pLDDT should not carry excessive
weight, motivating interface-specific ipSAE2 assessment. Whole flexible-L4
confidence can differ from confidence in its reactive amide placement. Retain
the published whole-ligand ipSAE2 definition; any local amide-confidence
diagnostic is separate and must not inherit a published classification cutoff.
Neither score has an activity-calibrated Nyl12 threshold. Physically valid,
catalytically plausible predictions can support a bounded hypothesis screen;
they do not prove enhanced catalysis, binding affinity or a correct mechanism.
Long MD/QM/MM validation is reserved for a few reproducible candidates.

## Historical confidence audit H

All rows below use the older installed Lightning fork, custom local
precursor-derived MSAs and step scale 1.0. Ranges span two seeds, not error bars.

| Sequence | Protein atom pLDDT | PA6 atom pLDDT | Global ipTM | Ligand ipTM | Chemical outcome |
| --- | --- | --- | --- | --- | --- |
| WT | 70.9–71.5 | 21.3–28.1 | 0.453–0.460 | 0.429–0.447 | Both valid; each relaxed model has two Tier A and one Tier B site |
| design03 | 69.6–70.4 | 19.9–20.3 | 0.471–0.472 | 0.420–0.425 | Both valid; zero relaxed Tier A/B sites |
| design07 | 51.6–53.1 | 13.0–14.1 | 0.314–0.320 | 0.334–0.339 | Both invalid before Amber; relaxed results unavailable |

These scores alone neither establish nor refute a useful reactive-amide pose.
Existing raw ipSAE2 profiles are retained in the baseline audit; fresh matched
ipSAE2 scores are part of the new workflow comparison. The raw chemical defects
were independently confirmed, but their inference-level cause remains unresolved.
Fresh preprocessing reproduced WT-pass/design07-reject outcomes. A separate
read-only rescue found matching hashes for all 78 reconstructed feature tensors
and all decompressed saved NPZ member payloads in both controls. Serialized
object-array byte equality is not semantic unpickling; independently reproduced
features do not establish identical prediction RNG state or cache causality.

## Evidence and execution

**Launched 28 November, 23:03 EST:** two source-pinned Violet GPU seed workers
and the automatic collector are active. Public-server MSAs for all three
sequences passed native-parser checks. The local native batch runs once on
GPU0 before its prediction queue; GPU1 starts the standard/server arm. An
independent CPU-only ipSAE2 sidecar waits for both seed workers' terminal
records. Prediction quality and workflow equivalence remain unresolved.
See [current sessions](CURRENT_JOBS.md). Preparation checks passed: 14 native-MSA
tests, nine primary-queue tests and 13 ipSAE2 adapter tests; measured relevant
core coverage is at least 82%, with Ruff passing. This does not qualify the
future scientific predictions before their native outputs are assessed.

Campaign root:
`design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_lightning_quality_20261128/`.
`baseline_audit/` retains the six-model, 24-site and 192 directed chain-pair
confidence tables, original source links, hashes and comparator-recovery tests.
`software/`, `msa_protocol_audit/` and the matrix execution receipts record the
new workflows independently. Scripts, hashes, locks, exact commands, logs and
process/scientific acceptance remain separate. The existing relay US jobs
continue unchanged; no current inference environment is updated in place.
