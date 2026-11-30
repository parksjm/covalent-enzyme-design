# Nyl12 tail designability: bounded literature audit

Observed 2026-11-30 UTC (29 November local session). Static evidence review;
no production masks, sources, jobs or protonation states changed. Parent lead
requested this bounded review; selected model/effort inherited from parent.

## Decision

The proposed **221–229 plus L235** arm is scientifically defensible as an
experimental design hypothesis, with **230–234 retained**. None of 221–229 or
L235 has a demonstrated Nyl12-specific processing-essential assignment in the
sources reviewed. This is absence of identified evidence, not a guarantee of
processing. Preserve the same remaining protection/interface rules; contacts
alone do not establish lethality. A mature eight-chain prediction cannot test
precursor self-processing. Advance with measured soluble expression, mature
alpha/beta fraction, assembly and substrate activity, retaining WT controls.

## Exact identities and numbering

Canonical 221–235 is **QPKKPFWPEPKNTTL**. N232 is P1, T233 is P1-prime,
T234 P2-prime, L235 P3-prime. P230 and K231 are P3 and P2. Positions221–229
are P12–P4. The existing nongap alignment maps221–234 to NylC255–268, while
L235 maps to **NylC S270**, after an inserted NylC I269. Do not apply one
constant offset past234. See `position_mapping.csv`; this is an existing global
homolog alignment and does not certify a local structural equivalence.

## Primary maturation evidence

[Negoro et al., FEBS J. 2023](https://doi.org/10.1111/febs.16755), Table1,
Fig.4 and pp.3405–3407,3412–3414: NylC cleaves N266–T267. N266A/G retain
partial processing (~40–57%); retain analogous Nyl12 N232. Its P2 Gly265
carbonyl participates in a proposed precursor network; aligned Nyl12 K231
retains a backbone carbonyl, so a Gly side-chain requirement does not follow.
P230 is conservative nearby context, not independently proven essential.

NylC loop258–266 rearranges after cleavage; mature261–266 lack clear density,
and Pro260 moves ~11.6 Å. This supports mobility, not unrestricted mutation
or universal exclusion from substrate contacts. No tail-contact lethality
follows. Fully processed (>99%) functional NylC GYAQ includes E263Q, aligned
to Nyl12 E229: compatible in that combined background, not an isolated mutation
test in Nyl12. No L235-specific requirement was identified. Its aligned NylC
residue is Ser270, further limiting an invariant-Leu argument.

The paper's precursor MD and proposed proton-transfer networks do not establish
mature-state protonation. Existing `docs/negoro_2023_mechanism_audit.md` and
`docs/propka_asp_pair_pilot_20261116.md` explicitly separate those questions.

## Where the old protection came from

- `/data/jpc/code/redesigner-agent/configs/prod_20260620_agentic_start.yaml:36`
  protects223–232 because the alpha tail is likely disordered and should not be
  redesigned during active-site-loop optimization; this is scope/risk policy.
- That repository's `configs/agentic_lessons.yaml:71` uses222–232, with an explicit
  operator-override rule at line72. No residue-resolved essentiality study is
  supplied by that rationale. Its BapA citation is a mechanistic analogy.
- `/data/jpc/enzyme-substrate-modeling/configs/nyl12_focused_redesign_pa6_20261016.json`
  protects222–232 and beta1–3. This mechanically includes L235, without a
  residue-specific explanation. Current project
  `docs/figures/nyl12_sequence_protection_20261127/SI_caption_and_inventory.md:20`
  calls221–232 PI policy and L235 a mature beta N-terminal-context precaution
  without demonstrated residue-specific catalytic function.
- The local commercial-polyamides manuscript paragraph[P41] omits the alpha
  tail from modeled loop analysis because it is considered unstructured; it
  does not report a processing mutagenesis experiment on this segment.

The parent relayed the PI's newer proposal to consider221–229 and235 while
keeping234. That scoped proposal supersedes earlier blanket-tail policy for
assessment; production policy was deliberately not changed by this review.

## Per-group recommendation and uncertainty

| Group | Recommendation | Remaining uncertainty |
|---|---|---|
| Q221–E229 | Candidate limited variation; same lengths and copy ties | Folding, precursor geometry and processing kinetics not established |
| P230/K231 | Retain in this first arm | Near P1; P2 backbone network is homolog-informed, not side-chain proof |
| N232/T233 | Retain | N232 mutation impairs homolog processing; T233 is maturation/catalytic nucleophile |
| T234 | Retain per PI scope | This audit does not call it individually proven essential |
| L235 | Candidate variation, separately identifiable from tail-only effects | Immediate beta context can affect local packing; no direct Nyl12 mutagenesis found |

No blanket Gly/Pro restriction is justified by this evidence alone. Conservation
or structural constraints must be assessed site by site. A combined tail+L235
arm will not identify which group caused a phenotype; preserve tail-only and
L235-only comparisons if causal attribution is required. The independent
contact/conservation audit can narrow choices without turning proximity into
chemical essentiality.

Verification: mapping recalculated by counting nongap characters in both saved
alignment rows, exact221–235 identities checked against project protection
inventory. Source/output SHA256 hashes retained in `manifest.json`. No code
was changed; pytest and coverage are inapplicable to this evidence artifact.
