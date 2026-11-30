# Independent Nyl12 design versus WT MD comparison

Observed implementation: 30 November 2026. This analysis procedure is separate
from LigandMPNN generation, Boltz prediction, Amber minimization and filter/rank.
It neither submits MD nor changes an existing trajectory. No trajectory cohort
was scientifically accepted by adding this procedure.

Use the single retained manifest template
[`examples/design_md_comparison_manifest.template.json`](examples/design_md_comparison_manifest.template.json).
Replace placeholders with **existing, qualified** input paths and SHA256 values;
never convert missing scientific evidence into a positive acceptance assertion.
Two independent replicas per cohort are the minimum accepted by the interface;
more replicas are preferable for a useful uncertainty estimate. All cohorts
must contain the same seed set and exact declared scientific protocol.

```bash
uv run python scripts/compare_design_md.py run \
  --manifest /absolute/path/run_manifest.json \
  --output /absolute/path/new_md_comparison
```

This one command reads accepted NetCDF trajectories, resolves explicit topology
atom descriptors, measures all 48 site/ligand/internal-amide combinations per
frame, then compares WT with each design. It writes immutable input manifests,
per-replica `frames.jsonl` and `qualification.json`, a derived
`comparison_manifest.json`, and authoritative `comparison.json`. Existing output
directories fail. Failed attempts remain evidence; retry with a new directory.
Nothing invokes a scheduler, simulation executable, prediction or minimization.

For an already qualified geometry dataset:

```bash
uv run python scripts/compare_design_md.py check --manifest /absolute/path/comparison_manifest.json
uv run python scripts/compare_design_md.py compare --manifest /absolute/path/comparison_manifest.json --output /absolute/path/new_comparison.json
```

`check` verifies protocol and source evidence pins; `compare` additionally checks
every frame's coverage/timing and computes occupancy. To produce just one replica,
use `produce --manifest replica_producer_config.json --output new_replica_dir`.
The producer configuration is the `producer` object in the run manifest.

## Required evidence and topology mapping

All paths are absolute and hash pinned. Each producer lists topology, ordered
trajectory segments, source ligand MOL2, native reference CIF, explicit normalized evaluator
atom mapping and existing scientific MD acceptance evidence. The latter has:

```json
{
  "scientific_acceptance": true,
  "protocol": {"...": "the exact complete protocol object from the manifest"},
  "seed": 101,
  "input_sha256": {
    "/absolute/system.prmtop": "its SHA256",
    "/absolute/production.nc": "its SHA256"
  }
}
```

This evidence is an independently reviewed scientific prerequisite, not merely a
process completion receipt. If an old job has no such accepted record, first
review its retained protocol, state, parameters, temperature and trajectory
acceptance; this tool deliberately does not invent an adapter that certifies it.
The protocol must explicitly record protonation, temperature, force field,
parameter release, integrator, solvent, restraints, production protocol,
equilibration, geometry method and mapping contract. Protocols must match exactly.
Accepted MD times include preparation; `time_offset_ps` removes it. Output
production endpoints must match `first_time_ps`, `dt_ps` and `frames` exactly.
No implicit trimming, thinning, missing frames or changed horizons is permitted.

`canonical_mapping.json` (the existing filename; its atom keys are normalized
evaluator indices, not biological precursor numbering) contains `protonation` equal to the protocol field,
`atoms`, `ligand_maps` and `proton_inventory`. Each heavy-atom entry is:

```json
{
  "chain": "E", "residue": 1, "name": "OG1", "element": "O",
  "topology": {"residue_index1": 123, "resname": "THR", "atom": "OG1"}
}
```

`residue_index1` is an example only; use the actual topology. There is no residue
929 assumption. Biological canonical numbering always refers to the precursor:
**Thr233**, Thr234, Asp272 and Asp274. The evaluator internally uses alpha
chains A-D at 1–232 and normalized chain-local beta indices 1–96 for E-H.
For beta atoms, biological canonical residue = evaluator local index + 232:
local beta1 = Thr233, beta2 = Thr234, beta40 = Asp272 and beta42 = Asp274.
The example `E, residue: 1, OG1` above therefore identifies biological Thr233 OG1,
not precursor residue 1. This normalization does not alter topology descriptors.
Map heavy atoms for Phe113, Asn186, Thr233/234 and Asp272/274 at every site,
including the scaffold backbone and native diagnostic atoms. Map all source-graph
heavy atoms of I-L, each with evaluator ligand residue index 1, preserving distinct physical
ligand identities. `ligand_maps` maps each actual ligand atom name to its source
MOL2 name: `{"I": {"actual_name": "source_name"}, "J": {...}, ...}`.
The existing graph reader identifies all three internal amides, verifies ligand
inventories and elements; the adapter verifies each declared amide bond against
topology connectivity. No coordinate-based bond inference is performed.

`proton_inventory` has exactly the three roles `nalpha`, `asp272`, `asp274` for
each of AE/BF/CG/DH. Each entry gives `site`, `role`, a `topology` atom descriptor
and the explicit bonded `hydrogens` names. Nalpha must map to biological Thr233 N (internal evaluator beta1 N)
and own two or three hydrogens. An Asp role maps to biological Asp272/Asp274 OD1 (internal beta40/beta42); **both oxygens'
protons are checked**, allowing zero or one per carboxyl. Topology residue names
and the exact explicit state remain pinned in the accepted input/mapping record.

Pin `design_md_geometry_producer.py` in `inputs.producer_source`; the producer also
records the actual local scientific source closure hashes and NumPy, SciPy,
ParmEd and RDKit distribution versions. Preserve the qualified environment/lock
alongside the acceptance evidence; versions alone do not qualify parameters.
`producer_argv` records the exact invocation. The approved positive-phi reference
manifest is separately hash pinned and must explicitly bind `target_phi_sign=1`.

## Geometry, statistics and interpretation

The adapter uses the established all-amide evaluator and projected Herschlag phi.
For each site it images atoms around that site's Thr OG1 with the existing
triclinic minimum-image routine. Native Thr diagnostics use the existing scaffold
alignment and displacement/dihedral thresholds. Invalid geometry fails explicitly.
The signed gate filters Tier A/B and **positive** phi before its established
maximum-cardinality one-to-one site/ligand assignment. One ligand cannot occupy
multiple sites in an assigned frame. The legacy tier definitions are preserved.

Report assigned Tier A, exclusive Tier B and inclusive A/B occupancy for every
site and independent replica. Native Thr remains a separate diagnostic and never
filters catalytic occupancy. Four sites remain nested within each replica;
cohort means give replicas equal weight. Sample SD/range and matched-seed WT
deltas describe between-replica spread, without treating correlated frames or
sites as independent samples. Ten-ns blocks and chronological halves show time
persistence; neither establishes sampling convergence. These geometric occupancies
do not measure affinity, activity, kinetics, PMFs or barrier improvements.

The historical `analyze_design_md_geometry.py` uses a fixed original amide and
residue arithmetic; `analyze_matched_wt_occupancy.py` covers a different explicitly
mapped WT experiment. Their raw outputs cannot be silently relabeled as complete
positive-phi any-amide inputs. Reproduce geometry from qualified trajectories
with the explicit mapping above. Synthetic NetCDF tests exercise the full native
fit, all-amide measurement and periodic wrapping without requiring a real MD run.

Reports carry explicit `numbering_definitions`: AE is alpha chain A plus beta
chain E; BF, CG and DH follow the same pairing. All four sites contain biological
Thr233. Per-site labels identify physical copies, never a renumbered biological
residue. Template metadata repeats this distinction without changing the atom-map
API, phi definition, geometry method or topology mapping.
