# Diagnosing the first TS-derived Nyl12 design screen

29 November 2026. This audit concerns 24 generated sequences and the six
completed WT/design04/design22 predictions and Amber endpoints. Only two
designed sequences have been independently modeled, with two seeds each.
Their failed catalytic poses are computational observations, not experimental
evidence that the variants cannot bind or hydrolyze PA6.

## Findings that constrain the explanation

| Hypothesis | Evidence | Interpretation |
| --- | --- | --- |
| Wrong sequence-design model or no ligand context | Native argv uses `ligand_mpnn`, `ligandmpnn_v_32_010_25.pt`; ligand and fixed-sidechain context both enabled | Contradicted for this cohort |
| Excessive sampling temperature | Actual temperature is 0.1, eight samples per parent | A conservative setting; changing temperature is a diversity experiment, not an established repair |
| Too few mutable positions | 227 mutable and 101 protected positions per 328-residue precursor | The current sequence space is already broad |
| Wrong active copy drives sequence ties | Weights 1,0,0,0 target the actual reactive A/E copy in all three parents | No wrong-copy error; do not average in three substrate-free sites without a new rationale |
| Collapsed design MSAs | Native processed alignments have 8,192 rows for every WT/design chain family, mostly distinct | No depth collapse; depth alone does not certify pairing or evolutionary information |
| Lower protein confidence explains failure | WT protein atom pLDDT 74.69–74.80; designs 74.96–76.05 | Protein confidence is comparable, not systematically worse |
| Protein scaffold or catalytic core is grossly distorted | Common-parent RMSDs below | Not supported as the main explanation for several-angstrom ligand-contact failures |
| Broad mutability guarantees local pocket flexibility | Only 2–3 PA6-contact positions within 4 Å and 6–7 within 6 Å are mutable | A concrete mismatch between extensive global redesign and restricted first-shell redesign |

The checkpoint was trained with 0.10 Å coordinate noise. Its atomic context
contains coordinates, elements and masks, including the protected sidechains.
This is the intended ligand-aware model. Sequence likelihood conditioned on
those coordinates does not guarantee that an independent, unguided E–S
prediction will place flexible PA6 in the target pose. The official
[LigandMPNN description](https://www.nature.com/articles/s41592-025-02626-1)
and [inference documentation](https://github.com/dauparas/LigandMPNN) support
this distinction between contextual sequence design and downstream validation.

## Sequence recovery

Recovery is exact WT identity over an explicitly stated positional denominator.
One tied precursor counts once; four identical copies do not provide four
independent sequence samples. All 24 designs retain every protected identity
and satisfy the four-copy ties.

| Cohort | Mutations | Full precursor recovery | Recovery at mutable positions |
| --- | ---: | ---: | ---: |
| All 24 designs | 98–111 | 66.16–70.12% | 51.10–56.83% |
| relay20261129_04 | 104 | 68.29% | 54.19% |
| relay20261129_22 | 101 | 69.21% | 55.51% |

The denominators are 328 total, 227 mutable and 101 protected positions.
The 101-position protection policy must not be described as a 101-position
variable mask. Native-sequence recovery is descriptive, not an objective to
maximize or a catalytic-activity score. Full-chain recovery is inflated by
the necessarily unchanged protected positions. Whole-sequence redesign is
possible, as demonstrated by the original
[ProteinMPNN paper in Science](https://doi.org/10.1126/science.add2187), but
fold recovery does not establish preservation of this enzyme's substrate
pose, maturation or catalytic function.

The local mask is more restrictive than the global count suggests. Across
the three parents, 10/12, 11/13 and 10/13 reactive-protomer residues within
4 Å of true PA6 heavy atoms are protected (77–85%). Only canonical 111/112,
plus 188 in the later parent, are variable in that immediate contact shell.
Within 6 Å, 17/24, 17/23 and 18/25 positions are protected (71–74%), leaving
6–7 mutable positions. The count uses nearest residue/PA6 heavy-atom distance,
not an assumed hydrogen bond or sidechain-only contact. These data identify
a plausible scope mismatch: extensive remote changes accompanied by limited
first-shell sequence freedom. They do not establish which protection is
unnecessary or prove that freeing more residues would improve binding.

The trained model did respond to PA6 itself. Retained qualification records
translate only the 33 PA6 heavy atoms by 0.5 Å while leaving the 37 fixed
protein-sidechain context coordinates unchanged. The maximum logit changes
are 1.56/0.96/1.43 for the three parents. Thus PA6 conditioning is demonstrable,
rather than inferred solely from a context flag; it still does not guarantee
the desired downstream pose.

## Protein-only structural comparison

The same maximum-bin parent is used for the comparison below. Values are
post-Amber ranges across two seeds, in Å. The catalytic column is the 51
heavy atoms of Phe113/Lys156/Asn186/Thr233/Asp272/Asp274 at the reactive A/E
site, after applying the common whole-tetramer backbone fit.

| Sequence | Tetramer backbone RMSD | A/E catalytic heavy-atom RMSD |
| --- | ---: | ---: |
| WT | 2.44–2.63 | 0.88–1.08 |
| design04 | 1.99–2.18 | 0.89–0.96 |
| design22 | 2.52–2.61 | 0.67–0.78 |

All 5,248 required N/CA/C/O atoms are present. The audit covers all three
parents, native and relaxed models, all four physical protomers and all
required catalytic atoms. Independent protomer-backbone and catalytic-site
fits are reported separately; the latter must not hide displacement relative
to the surrounding protein. Asp oxygen exchanges and the connectivity-preserving
Phe ring exchange are allowed; Asn O/N exchange and mirror fits are forbidden.
All 24 paired-chain permutations were tested as a sensitivity analysis; the
largest improvement is only 0.034 Å, and primary canonical pairing is retained.

WT has as much or more scaffold displacement as the designs. Design22 can
retain a catalytic protein core close to the parent while placing the substrate
poorly. For example, its postrelaxation Asn186–substrate O distances are
6.75–7.92 Å, whereas A/E Asn186 ND2 moves by only 0.54–0.69 Å relative to the
same maximum-bin reference after the protein fit. This supports a ligand-pose
defect rather than wholesale destruction of the catalytic scaffold. Subtle
packing, electrostatics, local conformation and true binding preferences can
still differ. These static comparisons cannot separate an inferior sequence
from an incorrect predicted ligand pose.

The actual native generation records identify design04 as
`maximum_bin_primary_01` and design22 as `later_shoulder_provisional`.
The first structural audit mislabeled design22's source as the earlier
shoulder; its complete all-parent numerical results remain unchanged.
`structure/results_attempt02/` corrects the lineage flags and source-specific
table, with native generation/sequence-identity evidence. The older attempt is
retained. The common-reference table above is unaffected.

## What to test next

1. Preserve the existing two design hypotheses and all 24 sequences. Do not
   equate failed unguided poses with experimental inability to bind.
2. A bounded pose-controlled test is acceptable as a quick diagnostic, not
   the general design or modeling approach. If used,
   place a chemically valid, noncovalent WT E–S pose into WT and design04
   using protein alignment, check clashes, and use matched restraint-release
   preparation followed by unrestrained Amber relaxation. This tests local
   accommodation independently of unguided pose generation. A retained local
   pose is not a binding-free-energy measurement; matched short MD would then
   assess persistence. Do not transplant a covalent TS into an MM E–S topology.
   This reflects the PI's explicit preference on 29 November; independent,
   unguided pose recovery remains the main screen.
3. For additional prediction sampling, select a small, diverse subset of the
   remaining 22 already generated sequences before generating many more.
   Rank across parents and pocket contexts, rather than solely by global
   sequence likelihood or sequence recovery. Keep WT controls and independent
   seeds. No additional models or MD were launched by this diagnostic audit.
4. Keep temperature 0.1 as the baseline. A later matched 0.1/0.2 temperature
   or checkpoint-noise comparison can test diversity, one variable at a time.
   Neither increased temperature nor removal of protections is an established
   solution to the observed pose problem.
   Review the extra pocket protections separately. The PI subsequently allowed
   exploration of 221–229 and L235, including the contacting 226/227 pair;
   retain 230–234 and the catalytic core. Positions 50/270/271 remain outside
   this scoped release. Resolve structural/interface/maturation reasons rather
   than broadly deleting the other protections.
   A small local-mask comparison is more informative than indiscriminately
   making the rest of the sequence variable. No protection was released here.
5. Single-sequence prediction is a diagnostic arm, not automatically a better
   method for a partially redesigned sequence. The current MSAs are deep;
   [Boltz documentation](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)
   supports `msa: empty` but cautions about accuracy. Cached-MSA versus
   single-sequence comparisons must keep inference settings and seeds matched.
6. Apply the PI's MSA-scale rule: ColabFold-server MSAs are allowed for a few
   tens to a few hundred sequences; larger campaigns must use LightningBoltz
   and local searches. Reuse exact caches across seeds/copies. Use Violet's
   existing local database for local-MSA work. Qualify
   LightningBoltz on identical saved inputs before a larger campaign; the
   unresolved implementation/MSA comparison in
   [the qualification record](BOLTZ_LIGHTNING_QUALIFICATION_20261128.md)
   remains in force. No server resubmission, software update or database copy
   is needed for this completed audit.

## Protections and inspection labels

### Later PI-directed tail exploration

The latest scoped proposal allows exploratory variation at 221–229 and L235,
while retaining 230–234, Phe113/Lys156/Asn186 and 272–276, together with the
other structural/interface protections. The earlier v101 list below describes
the historical cohort and remains unchanged in those inputs/receipts.

Canonical 221–235 is QPKKPFWPEPKNTTL. N232–T233 is the cleavage bond.
The [maturation evidence review](../analysis/nyl12_tail_designability_20261129/literature_review/review.md)
identifies no residue-specific Nyl12 proof that 221–229 or L235 must remain
unchanged. In the homologous NylC study [Negoro 2023](https://doi.org/10.1111/febs.16755),
mutation of the P1 Asn reduces processing; it supports retaining N232 and
nearby 230–234 for this first arm. L235 aligns to NylC S270, rather than an
invariant Leu. Functional fully matured NylC GYAQ includes the E263Q substitution
aligned to E229, but its combined background prevents a single-mutation claim.

| Prospective mask | Protected | Mutable |
| --- | ---: | ---: |
| Historical control101 | 101 | 227 |
| Release 221–229 | 92 | 236 |
| Release L235 | 100 | 228 |
| Release both | 91 | 237 |

These are **mask comparisons**, not isogenic variants differing only in the
named tail positions: the original 227 positions remain mutable. For causal
experimental attribution, introduce a selected tail/L235 change into the same
otherwise identical parent. The masks are prepared with hashes and four-copy
ties under `analysis/nyl12_tail_designability_20261129/prospective_masks/`.
Profile-aware native generation/validation must pass before sampling. No new
sequence was generated and legacy protection constants were not weakened.
Mature E–S geometry alone cannot establish precursor processing; retain WT
controls and measure mature alpha/beta fraction for any advanced tail variant.

Substrate contacts do not by themselves imply lethality or steric blockage.
F226/W227 approach PA6 in all three parents, so this release directly opens
additional first-shell sequence choices. Their hydrophobic contacts might
support binding or affect access; removing them may help or hurt. The
chronological trajectory audit distinguishes ordinary contacts from clashes
and reports occupancy and atom identities separately.

The PI corrected the proposed minimal list during this audit. Retain canonical
113, **156**, 186, **221–235** and **272–276**, plus the audited structural/
interface protections (101 total). Position159 is Arg; the NylC Lys189
correspondence is Nyl12 Lys156. Asp272 remains protected. Some tail/context
positions are conservative protections rather than individually proven
catalytic residues; see `nyl12_sequence_protection.py`.

`before_biological_Thr233.pdb` means **Boltz, before Amber relaxation**.
`after_biological_Thr233.pdb` means **after Amber relaxation**. In both cases,
“biological” specifies residue numbering: beta Thr233 instead of mature-local
Thr1 or Amber residue929. It does not certify biological activity. Existing
immutable filenames and checksums are preserved; presentation labels should
say **Boltz, unrelaxed** and **Amber, relaxed**, with numbering in metadata.

## Reproducible artifacts and entry points

- Sequence audit: `scripts/analyze_design_sequence_recovery.py`; results at
  `analysis/nyl12_design_failure_audit_20261129/sequence/results/`.
- Structural audit: `scripts/analyze_design_structure_comparison.py`; explicit
  source-parent map and expected model count are required. Authoritative
  corrected results are at `analysis/nyl12_design_failure_audit_20261129/structure/results_attempt02/`.
- Settings/MSA/confidence and native context evidence:
  `analysis/nyl12_design_failure_audit_20261129/settings_msa/`.
- Native arrays, mapping checks, source/input hashes, proper-rotation tests,
  frozen implementation snapshots, tmux logs and separate process/scientific
  acceptance are retained. No current QM/MM or US worker was changed.
