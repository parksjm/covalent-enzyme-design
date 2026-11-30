# Native Nyl12 PA6 grouped confidence, 30 November 2026

The actual ten-lead batch is complete: WT and tail11/28/43/44, two seeds each,
40 native PA6 molecules. `best10_results01/acceptance.json` records 1480
numerical comparisons with accepted legacy native scores and unchanged native
artifact hashes. The WT/design initial canary passed296 comparisons; the v2
WT/design/ambiguous-site canary passed separately. No production installation,
new design, MD, US, Amber, protonation or coordinates were changed.

`cohort90_job01/status.json` is the live process state for the authorized full
cohort: ninety native-QC-accepted models, one quarantined native model and
seven unavailable predictions (98-case inventory). `cohort90_results01` retains
per-case JSON and CSV immediately after successful hashing/parity checks.
`progress.jsonl` is append-only completed-case evidence. Final aggregate CSV/JSON
and `acceptance.json` appear only when all ninety finish. Process completion
and scientific interpretation remain separate.

## What is scored

For every native PA6, select the UNION of ENTIRE protein chains with any native
heavy-atom contact ≤5Å; report an8Å sensitivity union, fixed all-eight-chain
control, assigned physical alpha/beta pair, and every individual protein chain,
including chains without contact. V2 also retains all four verified native
alpha/beta pairs against every ligand independently of nearest-site assignment.
Contact tables retain minimum heavy-atom distance, residue/ligand-atom contact
counts and heavy-atom pair counts at both radii. Contacts select chains only;
no distance-based PAE scoring-atom censor is introduced. All33 PA6 atoms remain.

`score_12` aligns on the protein union and scores whole PA6; `score_21` reverses
the direction and retains the upstream protein PAE≤10Å criterion. Both n0,d0,
winning frames and alignment-pool sizes are retained. A zero reverse score with
n0=0 is explicitly distinct from an undefined empty contact group. Arbitrary
objects use full `(chn,mol)` identities. No individual-chain score is averaged
to construct a union score. Six alpha/alpha pairs per model retain official
native directional ipSAE2, ipTM and denominators. `alpha_pairs_exact.csv` in
best10 adds unrounded native Boltz ipTM directions; full-cohort alpha tables
already include these exact fields. Boltz confidence indexes scored then
aligned chain, and native_asym_id is read from the accepted mapping receipt.

Only matched original CIF/PAE/confidence triplets with accepted token-map
receipts are scored. Native site joins use case+native physical site+native
ligand, not matching ligand letters to relaxed models. tail21 seed2026113004
has native nearest-d1 ambiguity: J→BF+CG, K unassigned. V2 retains all four
ligands, marks their assignment explicitly and leaves unique physical-site
fields null; all-four-pair baselines remain available. Native confidence is
never presented as confidence recalculated after Amber.

## Runtime and ready CLI

Latest upstream01b8a0e8d160e37de6b4d230a6b99c458ab26f59 is copied byte-for-byte
in `frozen_source`; `source_manifest03.json` binds the full imported Python
closure and original uv lock. The production0.1.11 environment is unchanged.
Latest source is selected explicitly through PYTHONPATH. Historical protein
minimum d0 is explicitly1Å in every official call (`--protein-min-d0 1.0`
for the equivalent upstream CLI), rather than adopting latest2Å defaults.
No new dependency was added.

From the repository root, use a NEW output path:

```bash
PYTHONPATH="$PWD/analysis/nyl12_local_ligand_scores_20261130/frozen_source" \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
environments/ipsae2_20261128/.venv/bin/python \
analysis/nyl12_local_ligand_scores_20261130/run_cohort.py \
--metrics design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json \
--output /absolute/new/results
```

Actual persistent launch, complete exact argv, source/input hashes, logs and
four-hour timeout are in `cohort90_job01/{run.sh,command.json,job.log,status.json}`.
The frozen numerical adapter is217lines (v1) and v2 remains under300lines.

## Verification and interpretation

Four focused pytest tests pass (three score-adapter tests plus an asymmetric
native-ipTM matrix-index test), with100% of score-adapter executable lines covered
by Python stdlib trace (`adapter_coverage.log`), and Ruff passes. Existing
upstream qualification reports69 tests. The analysis entrypoint/driver coverage
was not measured; actual WT/design/ambiguous native canaries and source/input
checks exercise the scientific integration. Full repository tests were not
repeated because no shared production code changed.

`audit_best10.py` independently recomputes native PAE TM kernels with original
token indices, separately constructing contact5 and all8 frame pools. All80
scores agree within1e-12; for all40 ligands the all8 winner belongs to contact5,
so their equality is the expected max-over-frames property. Private token audit
is retained locally, never part of public exports. Public-safe summaries are
`best10_candidate_summary.csv` and `best10_group_membership_summary.csv` and
contain no sequences or coordinates. Do not publish `*_tokens.csv`, full
per-case outputs, or private audit artifacts.

The candidate summary averages eight ligand instances per candidate only as a
descriptive confidence summary; it is not an average-of-chains union formula.
Contact5/all8 means: WT0.031713, tail110.020829, tail280.016185,
tail430.017898, tail440.021256. All four design means are below matched WT.
The confidence comparison does not establish binding affinity or catalysis.
Adaptive group membership can add alignment frames; score gains from adding
chains alone are not affinity improvements. Geometry, retention, maturation,
assembly, activity and sampling gates remain separate.
