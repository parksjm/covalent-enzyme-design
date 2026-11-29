# Native Boltz assembly diagnosis, 28 November 2026

The observed off-protocol failure is seed-dependent collapse of repeated protein chains into nearly
superposed positions. It is already present in native CIFs, before any precursor
canonicalization, ligand remapping or Amber processing. This diagnosis launched
no GPU work and changed no global source or installed package.

## Direct evidence

Twelve native predictions were independently read with Gemmi. All have four
232-residue alpha chains A–D and four 96-residue beta chains E–H. The accepted WT
seed 20261126, both design03 seeds, and design05 seed2026112801 contain zero
protein–protein heavy-atom pairs within 1 Å. Every rejected prediction contains
hundreds, concentrated between two pairs of identical alpha chains and two
pairs of identical beta chains. These are distinct coordinate arrays, not exact
file/chain copies.

For WT2026112801 the main alpha pairs are BC/AD (164/156 contacts within 1 Å;
COM separations 2.95/2.89 Å), and beta FG/EH (99/92; 3.25/3.29 Å). For
WT2026112802 they are BD/AC (183/174; 4.17/4.34 Å) and EG/FH (98/95;
3.50/3.40 Å). See `pairs.csv` and `residue_blocks.csv` for all pairs and 10-residue
blocks. Whole-chain counts/CA-step geometry are in `assembly_summary.json`.
Cis-peptide CA distances near 2.92 Å occur at alpha27/beta33, also in n12c;
these are not broken backbone steps. No CA steps lie outside 2.8–4.5 Å.

Actual native dataset tensors are byte-identical across good WT20261126 and bad
WT20261127/2026112801/2026112802 for asym_id, entity_id, sym_id, mol_type,
residue_index, token_index, ref_space_uid, symmetric_chain_index,
connected_chain_index, msa, msa_paired and msa_mask (`native_features.json`).
All use the same checkpoint hash and flags, no template coordinates, same paired
precursor MSAs and same mature cuts. No evidence identifies preprocessing,
chain IDs, missing precursor fragments, input-cache corruption, ligand confidence,
or a change in installed weights as the reason these seeds differ.

The independent protein-only WT20261127 count is 590; the earlier assembly
receipt reports 591. That one-pair accounting difference remains unresolved and
does not alter the hundreds-of-contacts conclusion. Other quoted bad-WT counts
match 541 and 572.

## Restore proven settings: superseding historical audit

The PI requested comparison against established example inputs before launch.
That audit identified a concrete protocol regression: the historical executed
Oct8 mature eight-chain/four-NMA unrestrained runner used `--use_potentials`,
while the current native runner omitted it. Both already use `--no_kernels`.
The next controls restore proven settings; earlier “rescue” wording was an
incomplete interpretation before this historical audit, not evidence of an
intrinsic Boltz algorithm defect. Preserve all earlier off-protocol predictions.

Historical YAML and execution-log paths/hashes are authoritative in
`known_good_input_audit.json`. The cached historical native feature comparison
(`known_good_native_comparison.json`) verifies identical protein asym/entity/sym
IDs, residue/token indexing, symmetric-chain pairs and connected-chain pairs.
The historical mature cuts, protein sequences and A–D/E–H grouping match exactly;
four ligand copies I–L and absence of templates/contact constraints match too.
NMA chemistry and historical separate-chain full MSAs differ from current L4
and explicitly paired precursor MSAs; current paired features are audited above.

The original model30-family L4 input has the same eight mature protein chains
and identical zwitterionic L4 SMILES but only one ligand I, forced E1–I:C54
(3.0 Å) and A186–I:O49 (3.2 Å) contacts, and affinity binder I. It is therefore
not a matched four-ligand unrestrained precedent. Do not silently restore these
contact/ligand-count differences to the PI-approved current unrestrained arm.

The two approved controls retain bad WT seeds 2026112801 and 2026112802, exact
MSAs, sequences, ligand graph, checkpoint, recycles=3 and sampling steps=200;
add only `--use_potentials` in fresh output directories. Exact parent argv and
weights hash are retained in `two_wt_control_plan.json`. Root/preflight agent
owns launch qualification and execution.

Installed Boltz `main.py:1629` enables both FK steering and physical guidance
with this flag. `potentials.py:437` implements VDWOverlapPotential over atoms
in distinct non-connected chains, including protein chains; `:498` implements
SymmetricChainCOMPotential, a lower bound on repeated-chain COM separation.
This is standard coupled physical regularization, not an imposed D2 coordinate
constraint. A rescue cannot distinguish COM and VDW contributions without
separate ablations. No ablation campaign is proposed now.

Keep process completion separate from acceptance. Require existing identity,
protected-sequence, ligand-graph and raw-assembly/clash gates, preserve all 48
amide measurements, and additionally require that the eight-protein heavy-atom
contact graph at 4.5 Å is connected. `assembly_graph.native_protein_graph`
provides edges, counts and components; this necessary condition rejects four
separated dimers but cannot certify the correct native interfaces. Compare
interface-contact counts and permutation-invariant global core RMSD with n12c
as diagnostics; no new arbitrary RMSD cutoff is introduced here. That reference
fit is not yet implemented by this diagnostic directory.

## Reproduction and checks

Run both analysis scripts with the existing Boltz Python environment (Gemmi and
SciPy are already installed). `audit_assembly.py` reads original native CIFs and
processed NPZ arrays; `native_features.py` reconstructs actual stock CPU features
from already processed inputs without modifying them. Hashes of object-bearing
NPZ values are based on their canonical Python-value representation, never
object-pointer bytes.

Ruff checks/formatting pass. `uv run pytest .../test_assembly_graph.py
--cov=assembly_graph` gives 6 passed, 1 native-parser skip and 86% helper coverage;
the same focused test in the existing Boltz Python environment gives 7 passed.
The project's uv environment lacks Gemmi; no dependency was added. Coverage of
the extraction scripts is unmeasured. Original artifacts are preserved.
