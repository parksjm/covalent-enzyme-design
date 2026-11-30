# ipSAE2 latest-source qualification, 30 November 2026

The actual official-upstream `git pull --ff-only origin main` succeeded in
`source/`: `fe560f4c2461eeb91aebded61ac8c1e83b264f60` →
`01b8a0e8d160e37de6b4d230a6b99c458ab26f59` (0.1.11 → 0.1.13).
The production installation and all running source-pinned releases are unchanged.
Latest source runs through explicit `PYTHONPATH` in the original locked 0.1.11
environment; no dependency was added. Upstream dependency requirements match.
`provenance.json` records actual import location, full dependency versions, lock
hash and exact changed function signatures. `git_pull.log` is the actual pull.

The authoritative technical gate is `acceptance.json`; process completion is
separately recorded in `job01/status.json`. `upstream_pytest.log` reports 69
passing tests. Exact commands and environment overrides are retained in
`job01/command.json` and individual `*.process.json` records. Qualification
uses original WT and completed design06 native CIF/PAE/confidence artifacts,
with source identity receipts from the accepted 28 November qualification.
Input hashes are checked before/after; no relaxed or canonicalized coordinates
are scored against native PAE. This is an offline CPU job: one thread, no GPU,
niceness 10. It does not interrupt scientific engines.

## Protocol compatibility

**0.1.13 changes the default minimum protein d0 from 1 to 2 Å.** All historical
comparisons therefore explicitly use `--protein-min-d0 1.0`. The actual canary
compares all original chain-pair TSV rows and physically mapped protomer TSV
rows exactly with prior accepted outputs. It separately runs the latest default
and reports changed-row counts in `acceptance.json`. Adopting the 2 Å default
would define a prospective protocol requiring matched WT/design rescoring.
Do not mix those values with the historical series.

New `--region CHAINS:RANGES=NAME` selects inclusive polymer residue positions,
including discontinuous selections. mmCIF positions are `label_seq_id`, with
documented author-ID fallback. Native alpha/beta pairing differs across these
models and is taken from the previously verified protein-only assignment.
Named and nested `--group` definitions form deduplicated token unions. Original
full-chain rows remain. Extended mode enumerates all disjoint object pairs;
legacy unnamed whole-chain groups retain their earlier enumeration. Object
identity is `(chn, mol)`, so an integration keyed only by chain label is unsafe.
Raw extended TSVs and `*_objects.tsv` retain complete selection/token evidence.

## What the new functionality adds

- Physical alpha/beta protomers and unions of selected catalytic residues can
  be scored directly without altering native coordinates or PAE. Whole-chain
  grouping already existed in the prior release; arbitrary residue regions
  and named/nested groups are the new capability.
- The bounded illustrative catalytic union is alpha113/156/186 plus physically
  paired beta1/40/42; the separate alpha221–232 region exercises loop scoring.
  These are explicit implementation diagnostics, not a complete catalytic-site
  definition or a prospectively validated design-ranking feature. Only the
  first protomer is used for this region demonstration; all four whole PA6
  molecules and all four mature protomer groups are retained.
- `--region` accepts protein/nucleic-acid polymers, **not PA6 ligand atoms**.
  These tests restrict the protein alignment-frame pool while retaining all
  33 heavy-atom units of each PA6 L4. They do not implement reactive-amide-only
  ligand scoring. The direction remains one winning coherent protein frame
  averaged over the entire scored ligand, rather than one frame per atom.
- Loop-versus-protein scores may describe intrachain relative placement and
  covalent connectivity; they do not establish direct binding or catalysis.

`directional_diagnostics.csv` retains the local catalytic, loop and whole-protein
directions against all four native PA6 molecules, including n0, d0 and winning
frame. Identical ligand letters across WT/design are not established biological
site matches; these examples are not a paired site-ranking claim.

## Directions and denominators

`ipsae12` aligns on object1 and scores object2; `ipsae21` reverses them. The
numerator sums TM kernels over selected scoring units, divides by their n0,
and maximizes over valid alignment frames. For a scored protein/NA-containing
object, the default PAE cutoff is ≤10 Å. Protein d0 length counts qualifying
protein residues; mixed-group n0 counts all qualifying scoring units. For a
pure ligand object no PAE cutoff applies: n0=33 and d0=2 Å here. The reverse
PA6→protein direction can have n0=0 and score0. Group scalar `ipsae` takes the
maximum valid direction, so use the explicitly protein-aligned direction for
PA6 comparisons and retain both denominators. All regional directional values
are independently recomputed from original token-indexed PAE arrays with a
5.1e-7 TSV-rounding tolerance.

## Recommendation and next gate

Keep production unchanged. Qualify a separate frozen sidecar runtime for latest
source, explicitly retain the historical 1 Å protein minimum, and extend its
parser to `(chn,mol)` identities before promoting regions. An actual completed
native WT/design canary for that adapter must preserve every native-artifact
hash, match legacy results and bind exact region selections/directions. Any
2 Å adoption needs a separately labelled matched cohort. No universal cutoff,
activity improvement, affinity or barrier claim follows from these confidence
scores. Independent positive-phi geometry and physical/chemical checks remain.

Ruff checks cover the analysis script; no production code changed. The 69
upstream tests and real native numerical comparisons validate this bounded
software update. Code coverage was not measured for the analysis harness.

Primary implementation documentation:
[pinned upstream README](https://github.com/DunbrackLab/IPSAE2/blob/01b8a0e8d160e37de6b4d230a6b99c458ab26f59/README.md),
[objects implementation](https://github.com/DunbrackLab/IPSAE2/blob/01b8a0e8d160e37de6b4d230a6b99c458ab26f59/src/ipsae/objects.py),
[directional scoring](https://github.com/DunbrackLab/IPSAE2/blob/01b8a0e8d160e37de6b4d230a6b99c458ab26f59/src/ipsae/scores.py).
Exact upstream code/tests are preserved in `upstream_source_snapshot.tar.gz`.
