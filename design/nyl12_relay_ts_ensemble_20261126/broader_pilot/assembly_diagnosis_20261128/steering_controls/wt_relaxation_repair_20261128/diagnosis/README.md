# WT seed 2026112802: native covalent geometry failure

The invalid geometry predates Amber and canonical chain reordering. The original
native CIF already contains 101 protein backbone covalent distances above 2 Å
and 508 below 1 Å (N–CA, CA–C, C–O, consecutive-residue C–N). WT seed 2026112801
has zero in both categories. These broad diagnostic cutoffs are not a complete
structural acceptance specification.

| Stage | WT02 backbone >2 Å | WT02 backbone <1 Å | Maximum backbone bond |
|---|---:|---:|---:|
| Original native CIF | 101 | 508 | native G HIS26 N–CA 4.867879 Å |
| Canonical pair input CIF | 101 | 508 | canonical F HIS26 N–CA 4.867879 Å |
| Mature roundtrip PDB | 101 | 509 | canonical F HIS26 N–CA 4.867723 Å |
| Amber heavy PDB | 101 | 509 | sequential HIS1050 N–CA 4.867723 Å |

The extra distance below 1 Å in PDB is a threshold crossing from coordinate
rounding; it does not explain the native defect. The unchanged catastrophic
bond is sufficient to reject the preparation-bug and CG-only hypotheses for
this failure. This does not identify why the native prediction is malformed.

`contact_diagnosis.json` compares both preserved initial topologies/restarts and
minimization endpoints, accounting for Amber's explicit exclusion list and
active proper-dihedral 1–4 pairs. WT02 starts with 74 nonexcluded intramolecular
heavy-atom contacts below 1.8 Å (closest 0.269104 Å), 67 heavy 1–4 contacts below
1.8 Å, and a shortest 1–4 pair O(LYS523)–H(MET524) of 0.277982 Å. Its explicit
active pair scaling is SCEE=1.2/SCNB=2.0, matching WT01. Zero scale entries in
the raw parameter arrays are retained in the JSON and are not evidence that an
active pair has zero scaling. WT01 has no corresponding heavy nonexcluded
contacts below 1.8 Å and its shortest 1–4 distance is 2.077746 Å. The failed
endpoint retains the same severe contacts. Bond ordering and ordinary active
1–4 scales cannot repair native covalent-coordinate collapse.

The maximum-gradient oxygen is not the uniquely defective location: long bonds
and collapsed contacts occur in multiple chains, including alpha-chain ASN212
CA–C at 4.332238 Å. Longer minimization is unsupported. Qualify native covalent
geometry before Amber and inspect the native prediction failure independently.
No calculation was launched and no original input, global source, frozen phase,
US worker, topology or coordinate was modified.

Reproduce using `/data/jpc/code/ambertools26/venv/bin/python` with
`diagnose_contacts.py` then `trace_stages.py`; existing NumPy, SciPy, ParmEd and
gemmi suffice. JSON includes SHA-256 source digests. Contact distances are direct
Cartesian distances without periodic imaging (not a general periodic-clash
audit); full molecule counts include solvent. No chirality acceptance or
scientific endpoint acceptance is claimed. Extraction completed on both seeds;
script compilation is the appropriate code check for these isolated read-only
analysis scripts, and code coverage was not measured.

## Follow-up: native stereochemistry is also invalid

`chirality_diagnosis.json` and `diagnose_chirality.py` retain source hashes and
center identities under original native and canonical chain labels. CA uses
`dot(N-CA, cross(C-CA, CB-CA))`; Thr CB uses
`dot(CA-CB, cross(OG1-CB, CG2-CB))`. The WT01 majority signs agree with all
available complete centers in the existing `cif/n12c.cif` crystal reference.
Near-planarity is reported separately using absolute triple product ≤0.2 Å³;
this bounded diagnostic threshold is not yet a production acceptance gate.

| Structure | CA examined / inverted / near-planar | Thr CB examined / inverted / near-planar |
|---|---:|---:|
| Crystal reference | 1104 / 0 / 0 | 79 / 0 / 0 |
| WT01 raw native | 1168 / 0 / 0 | 84 / 0 / 0 |
| WT01 converged endpoint | 1168 / 0 / 0 | 84 / 0 / 0 |
| WT02 raw native | 1168 / 70 / 75 | 84 / 5 / 12 |
| WT02 failed endpoint | 1168 / 70 / 75 | 84 / 5 / 12 |

Canonical native counts equal their raw native counterparts. The failed Amber
minimization did not repair these centers. Sign inversions in severely distorted
centers are geometric defects, not a claim of a stable physical D-amino-acid
configuration. A future relaxed structure must independently recover the
correct stereochemistry and reasonable geometry; energy or force convergence
alone cannot establish a valid repaired protein. Missing crystal centers are
excluded rather than imputed. No production validator was implemented here.

## Strict gate release for new predictions and mature endpoints

`native_chemistry_gate.py` provides `audit(raw_cif: Path, output: Path) -> dict`
and `--input PATH --output NEW.json`; `.pdb` is detected explicitly and uses
project `pdb_atoms`, while CIF uses project `read_atom_sites`. Run with project
`uv run python` and `PYTHONPATH=/data/jpc/covalent-enzyme-design/src`. Exit 0
requires `accepted=true`; rejected structures return 2. Existing receipts are
never overwritten. Parser errors, nonfinite coordinates, missing required
protein atoms, backbone distances outside inclusive 0.8–2.0 Å, and inverted or
near-planar CA/Thr-CB/Ile-CB centers reject. CA signed volume is defined above;
Ile CB uses `dot(CA-CB, cross(CG1-CB, CG2-CB))`, expected sign +1. Crystal and
WT01 each have 80 complete Ile centers, all positive (ranges 2.012–2.733 and
2.597–2.714 Å³). All three chirality volumes must exceed +0.2 Å³.

These are physical QC bounds, not catalytic Tier definitions. Run alongside
the established sequence/ligand inventory, native assembly, force and pose
gates; none replaces another. Audit the original eight-chain native CIF before
Amber and the canonical eight-chain mature-local endpoint PDB after Amber.
The four-chain precursor export has artificial maturation gaps and is not the
correct endpoint gate input. Protein chains are grouped by stable identities,
with adjacent author-sequence C–N checks; atom row order has no effect.

Qualified release SHA-256:
`20ab9b5179f8944c820732fe91b003a1a7f7faa1acc9e2c697c7a1faf1d31c71`.
`test_native_chemistry_gate.py`: **16 passed; 97.14% statement coverage** with
`uv run pytest -q <testfile> --cov=native_chemistry_gate
--cov-report=term-missing --cov-fail-under=80`. Ruff formatting and lint passed.
Tests cover valid geometry, atom reordering, broken bonds, alpha reflection,
near-planarity, nonfinite coordinates, glycine, missing beta atoms, selective
Thr/Ile beta reflection, parser failure, CLI contract and real WT01/WT02 native
and endpoint acceptance. Exact project-uv CLI execution additionally wrote
`WT01_native_gate_release.json` (exit 0) and `WT02_native_gate_release.json`
(exit 2). No shared or frozen campaign code was changed.

**Superseding reviewed release:** the initial `20ab...` release above is retained
as `native_chemistry_gate.release1.snapshot`; its receipts remain historical.
The current validator SHA-256 is
`f8afbf33a69f80e75878c160b4a716ac34ef242ef69385873e6d1b41c7fb48b1`.
Lead review added explicit classification aliases HIE/HID/HIP→HIS,
CYX/CYM→CYS, ASH→ASP, GLH→GLU and LYN→LYS. This applies the same checks to
Amber-labelled protein residues while retaining their original labels in
violations and without modifying protonation or coordinates. All eight aliases
have canonical-equivalence and broken-bond-rejection tests. **24 tests pass;
97.25% measured statement coverage; Ruff formatting/lint pass.** Real WT01/WT02
native and endpoint integration tests remain passing. The pipeline must pin the
current full hash, not the superseded initial release.
