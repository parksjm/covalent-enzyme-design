# Nyl12 execution plan from December 2026

Updated 29 November 2026. This is the compact operational plan; prior dated
roadmap entries remain historical evidence. Scientific conclusions and actual
job acceptance are separate.

## Current evidence and expected checkpoints

| Relay histories | Accepted production per history | Retained after the fixed 5 ps discard | State |
| --- | ---: | ---: | --- |
| Original 57 | 100 ps | 95 ps | Complete |
| Older supplements 65 | 30 ps | 25 ps | Complete |
| New two-coordinate controls 24 | 5 ps accepted; approximately 7.5–8.6 ps live | 0 ps accepted | Target 15 ps production |
| New three-coordinate histories 28 | 0 ps production | 0 ps | Excluded approach/equilibration; target 15 ps production |

The native older-122 pool now has **140,800 retained observations**, 80 ps more
than the 139,200-observation freeze in the running controlled comparison.
Do not alter that frozen baseline. Before final publication, perform a canonical
merge/refit using every accepted eligible source, including the newer 80 ps;
keep each controlled comparison and its exact source identity separately.

At measured native throughput, the 24 controls should reach common 10/15 ps
around **29 November 17:45/19:45 EST**. The full 174-history controlled
comparison should become eligible around **30 November 12:00–14:00 EST**
at 10 ps, and **18:00–20:00 EST** at 15 ps, followed by validation and fitting.
DGX histories currently set the common horizon. These estimates include
remaining excluded approach/equilibration and assume sustained rates. They
are not convergence deadlines. Completed checkpoints supersede these estimates.

The 15 ps pilot retains 10 ps per new history and supports the existing paired
5 ps-block uncertainty procedure. We are **not** targeting 100 ps for every
supplement. First assess where more observations or a different coordinate
are needed. A proposed next cap is 30 ps for specifically named unresolved
histories, with a new source-bound continuation plan; no automatic blanket
extension or changed-method retry is authorized by this document.

## Workstreams and finite budgets

| Priority | Workstream | Current execution | Next release gate |
| --- | --- | --- | --- |
| 1 | Relay PMF | Existing sampling and 52-history collector continue; common 10/15 ps analyses automatic | Native parity, critical-region support, opposite-start agreement, endpoint basin definition and time-block stability |
| 1 | Nyl12 redesign | 24 new unique protected sequences and finite cross-scores accepted | Six-model input/execution/QC package qualified and exact MSA/prediction scope explicitly PI-approved; tmux prediction queue launched; new-label Amber follow-through still gated |
| 2 | Direct comparator | 40 actual direct-US engines continue on Violet; fixed-protocol watcher active | Same statistics and physical reference basins; audit actual proton channels before calling the marginal a direct-only mechanism |
| 3 | Deacylation | Main hydration run completed; two finite 25 ps branches continue | A chemically defensible reactive-water/base model and validated expanded-QM setup before chemical path or US |

No current scientific jobs were stopped by this checkpoint. Do not infer a
pause from old narrative entries: the live audit found 40 direct-US engines
and two hydration engines on Violet. Verbena has 16 new relay histories,
Azalea 24 earlier plus four new relay histories, and DGX eight new relay CPU
histories with zero GPUs. When a finite cohort finishes, re-evaluate actual
free physical cores. Moving a running history requires a validated checkpoint
handoff that prevents double execution and preserves chronology; no such move
is represented as already automated here.

## Relay and direct PMF acceptance

All native process, SCC, thermal, frozen-exterior, source and bias-energy checks
must pass. Then require empirical support across the relevant physical
coordinates, not just a connected global MBAR graph. Examine effective support,
dominant-frame/history weights, proton configurations and opposite-start
distributions in early activation, the addition region, the maximum and late
delivery. Check cumulative and trajectory-half stability with uncertainty;
the existing confidence intervals remain conditional on the sampled ensembles.

The endpoint reference must span and represent physical E–S/product basins.
Do not force a well, omit inconvenient states, change bins to lower the barrier,
or equate smoothness with equilibration. Proposed operational precision targets
for review are approximately 1 kcal/mol stability of barrier/basin differences
over successive additional blocks and a comparable statistical error budget;
these are not universal proofs of convergence. Slow orthogonal motion or
starting-state disagreement takes precedence over a narrow interval.

Use exact native two-/three-coordinate bias functions in one global MBAR fit.
Preserve the fixed discard once per continuous history, physical Hamiltonian,
atom mapping, proton inventory, temperature and uncertainty procedure across
comparisons. Different bias coordinates do not themselves change the unbiased
Hamiltonian. A mixed proton-channel marginal must not be advertised as an
isolated direct-mechanism barrier. Additional direct sampling is conditional
on useful support, not an automatic attempt to rescue a high barrier.

## Redesign proceeds alongside PMF convergence

The current exploratory parents are the actual BGP-maximum-bin structure
(s=0.687415) and shoulders at s=0.420701 and 0.578820. These are input-qualified
reaction-state structures, not verified first-order saddles. Retain the 101
protected positions, including K156/L235 and the maturation tail, and identical
sequences in all four copies. RFD3 remains outside the critical path.

The new 3×8 pilot produced **24 raw/24 unique sequences** with protection/tie
checks passed. The finite cross-score follower completed using those sequences
and generated no additional sequences. Scores across three reaction states and
the existing E–S context are sequence/structure compatibility diagnostics,
not activation energies or activity predictions.

All canonical substitutions are retained locally in
`design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/analysis_summary_20261129/candidate_summary.csv`.
Candidate names are scoped to this campaign; similarly named older sequences
must not be substituted.

The proposed modeling controls are relay20261129_22 (best overall cross-score,
101 substitutions) and relay20261129_04 (best sequence generated from the
actual maximum-bin parent, 104 substitutions). They differ at 68 of 328
canonical positions. This is a deliberately diverse structural qualification
pair, not a prediction of improved activity or an experimental nomination.

Next budget: **two designs plus WT × two matched seeds = six models** using
the qualified upstream Boltz/ColabFold-server workflow. The exact six-model
input/execution/native-QC package passed its tests and a real WT QC replay.
Automatic approval review initially held the external submission pending
explicit PI authorization for these new protein-sequence payloads and
https://api.colabfold.com. The PI subsequently approved the three submissions
and six predictions. The source-pinned tmux queue
nyl12_controls6_upstream_attempt02_20261129 started on Violet after a retained CLI-argument failure was corrected; fresh
WT MSA preparation completed and the first design is pending at the server. A running queue does not certify model QC.
The earlier hold is preserved as historical evidence. Complete sequences,
substitution tables and query payloads remain local rather than being included
in this public-Git checkpoint. The new-label Amber follow-through remains a
separate qualification gate; no downstream Amber/MD launch is claimed. Keep four unguided L4,
potentials, no_kernels, three recycles, 200 sampling steps and the currently
qualified step_scale=1.5, with exact native provenance. Lightning/local is not
yet a qualified replacement; its diagnostic does not block this default.
Require native chemistry/assembly QC before Amber relaxation, canonical atom
and residue mapping, ipSAE2 and positive-φ Tier A/B analysis over all four
sites and every candidate scissile amide. Do not impose one substrate register
or use PA6 pLDDT as an activity filter.

If structural results support promotion, allocate matched independent MD to
at most two designs plus WT, initially two replicas each with the established
100 ns comparison horizon. Audit mutation-dependent system charge, counterions,
substrate parameters and protonation before launch. Native-Thr similarity is
a diagnostic. Reserve expensive QM/MM comparisons for one or two finalists;
PMFs and verified PES saddles are not prerequisites for PI experimental
nomination. Purified WT plus a few candidates can test expression, maturation
and activity. Crude-lysate values, especially discordant K59E, are provisional
calibration evidence rather than precise kinetic ground truth.

## Deacylation needs a distinct scientific preparation step

Accepted distinct hydration sampling is **111 ps**: 101 ps main plus 5 ps new
sampling per fork, not 178 ps obtained by counting shared prefixes twice.
One ps is initial heating. Both forks are actively progressing toward their
finite 25 ps allocations. All accepted segments have been analyzed.
No frame passes O_water–C_acyl≤3.5 Å and O_water–C_acyl–O_carbonyl=95–125°.
The closest observed water is 3.9436 Å/80.08° and lacks a suitable direct base
contact. All waters remain MM; these runs search hydration and cannot model
water attack or water proton transfer.

Finish the current finite branches or stop at their existing candidate/failure
gates. If still negative, do not extend unbiased hydration indefinitely.
The next preparation decision is controlled water preorganization/access,
including possible one-/two-water relays and the position of the amine product.
Retain the amine/proton inventory in the primary branch; product departure is
a separately defined state, not deletion of atoms to improve a profile.

A real candidate water must be promoted to QM before testing chemistry.
One neutral water would nominally change 98→101 real QM atoms, preserve eight
link H and charge −2, subject to explicit topology/proton/electron audits.
Use QM/MM for the covalent acylenzyme; no classical Thr-acyl force field is
available. Reoptimize and qualify native energy/forces, SCC and atom mapping
for the new subsystem. Include water-entry/preorganization free-energy cost
when interpreting chemistry. Only after credible endpoints, proton balance
and a connected pathway exist should a deacylation US campaign be released.
Do not concatenate the 98- and 101-QM-atom PMFs or directly compare their
absolute energies: use a common Hamiltonian or a defined reference/free-energy
cycle. The prepared closest-water model preserves 104,922 atoms, all hydrogens,
4,165 movable atoms, eight link cuts and charge −2; adding the neutral water
changes 98→101 real QM atoms and 368→378 QM electrons including link H.
The builder passed topology/proton/electron/mapping checks; zero-step native
SCC/energy/full-force acceptance remains held. The 3.9436 Å/80.08° water is
explicitly a nonreactive preorganization starting point. No optimization or
chemical MD was launched. See the dated water-QM preparation receipt.
The deacylation PMF is **not production ready**.

## Operating with approximately one tenth of the GPT interaction

Run `./scripts/nyl12_status.sh` for the deterministic current checkpoint.
The tmux watcher `nyl12_december_milestones_20261129_v2` reads native evidence
every 30 minutes for up to 14 days. It uses **zero LLM calls**. Existing
mechanism-agent email plumbing sends only new completion/decision/error events;
the already-known baseline was primed without email. It retains notification
intents and avoids blind retries. No model server is needed.

Normal execution, monitoring, acceptance checks, analysis and bounded queues
run as scripts. Use GPT for one short milestone review, not repeated status
polling. Supply `latest.json`, this plan and only the referenced decision
artifacts. Read historical handoffs only for an unresolved question. A useful
review instruction is: "Read the current deterministic checkpoint; address
only new decisions/failures; preserve accepted protocols and running jobs;
report changes and the next gate concisely."

Release decisions remain with the PI/lead: new chemical states or coordinates,
subsystem/protonation/parameter changes, changed stopping criteria, expensive
candidate promotion and experimental nomination. Nemotron/RAG may retrieve
and summarize evidence; it is not qualified for autonomous scientific planning,
acceptance or job dispatch. Scripts cannot resolve an unknown mechanism by
themselves. Routine operation is now less interactive; newly qualified
continuations and deacylation chemistry still require their explicit gates.

Evidence: [sampling audit](../qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/low_interaction_readiness_20261129/sampling/sampling_audit.md),
[water audit](../analysis/low_interaction_readiness_20261129/deacylation/README.md),
[generation/scoring release](../design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/attempt02/README.md),
[notification/reporting plan](../configs/nyl12_continuation_20261129_release02.json).
