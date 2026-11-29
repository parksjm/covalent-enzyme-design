# Native LigandMPNN qualification of four selected US parents

The native CPU parser and `featurize` pass **4/4** inputs (`qualification.json`).
Source coordinates are untouched. Each parent contains a beta-local-numbered
PDB, coordinate mmCIF, source/local atom maps and an identity-remapped original
reference connectivity sidecar. The mmCIF is a coordinate export; its existence
does not assert TS bond orders. The source heavy map retains original Amber
atom IDs. Restart/proton and geometric acceptance remain authoritative in
`../retry_native_hosts/`.

- A–D: mature alpha canonical 1–232. E–H: mature beta canonical 233–328,
  LigandMPNN-local 1–96. A/E, B/F, C/G, D/H form the four copies.
- All 1,312 native query residues have complete backbone masks; no missing
  positions, inserted placeholders, coordinate padding or inferred sequences.
  Parsed sequences match original medoid01/03 controls and all four copies.
- One chain I contains the original single PA6 tetramer: residues P6N/P6I/P6I/
  P6C, 33 heavy atoms. Atom identity and order match both approved original
  parent contracts. No cloned substrate or alpha/beta peptide bond is added.
- All 101 protected canonical positions remain fixed in all four copies
  (404 rows), including 113, 156, 186, 221–235 and 272–276. The existing 227
  mutable positions give 908 mutable rows and 227 explicit four-copy ties.
  Identical sequences do not enforce identical thermally sampled coordinates.
- The three maximum-bin contexts remain distinct from the separately labelled
  earlier shoulder. None establishes a PES saddle, committor or converged PMF.

`qualify.py` is the exact executed parser/export script. `model_controls.py`
checks actual trained feature visibility after +100 Å mutable-sidechain and
+1 Å fixed E1 Thr OG1 perturbations. `full_forward.py` scores the existing WT
sequence with the trained encoder/decoder and compares a matched +0.5 Å x
translation of all ligand atoms. It never calls sequence sampling. Individual
job directories retain scripts, environments, process status and logs. Consult
`model_feature_controls.json` and `full_forward_acceptance.json` when present;
an existing/running job alone is not scientific acceptance.

Native model context comprises atom coordinates, elements and masks. It does
not consume the supplied reference bond-order graph, certify covalent TS
energetics, distinguish fractional bond orders or retain proton transfer in
these heavy inputs. The graph sidecar preserves the approved static reference
connectivity and mature ends; it is not a TS connectivity certification.

The existing local checkpoint has `atom_context_num=25`, `num_edges=32`,
`noise_level=0.1`; no model download or dependency was added. Native parser/model
source snapshots are preserved in `native_source_snapshot/` and hashed in the
acceptance JSON. Jobs expose no CUDA device and use one CPU thread. Full scoring
uses nice 15. Raw baseline/perturbed forward tensors are retained per parent.

`generation_plan.json` is reviewable preparation with `approved_for_launch=false`.
No new sequences are generated; the current pool of 12 remains unchanged.
Reproduction requires new output directories because scripts refuse overwrite.
Ruff lint passed; no production source was changed. Automated pytest coverage
was not measured for these bounded operational qualification scripts; native
parser, model feature and trained forward checks are the scientific verification.
