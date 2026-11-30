# Working agreements

- Use `uv`; ask before adding new production dependencies.
- Clarify the chemistry and intended products before changing implementation.
- Use typed function signatures, Google-style public API docstrings, and Python
  `logging` for operational messages. Follow PEP 8 and use Ruff.
- Keep modules small, preferably under 300 lines. Preserve entry points and
  isolate enzyme-specific configuration.
- Fail explicitly on missing prerequisites or invalid scientific inputs.
  Do not substitute methods, protonation states, or parameters silently.
- Run authorized scientific jobs in tmux with scripts, input/source hashes,
  environments, logs, and separate process/scientific acceptance records.
- Preserve all original artifacts and unrelated user changes. Delete backups
  only after verification succeeds, using safe deletion.
- Use `pytest`; run `uv run pytest` and relevant formatting/lint checks after
  edits when feasible. Ensure at least 80% coverage of new code and report
  when coverage cannot be measured.
- Keep responses compact: changes, checks run, and a short rationale.
- Record every agent/tool action, including delegated work and failures, in the
  active append-only action journal. Record intent before execution and outcome
  afterward; include permission mode, reason, affected-file hashes and rollback
  guidance. If logging fails, stop dependent mutations and repair the logging
  path. See `docs/action_logging_and_rollback.md` for the active journal and
  checkpoint procedure. Keep the user informed of meaningful changes.
- Use descriptive artifact/cache directory names. Keep identity hashes in
  metadata; do not use hashes as the normal user-facing directory names.
- For Nyl12 candidate reports use the registered informative aliases
  `N12-v<count>-T9fix/var-L235fix/var-<id>`; v counts allowed mutable
  positions per precursor and T9 means canonical221–229. Preserve original
  campaign IDs/paths and identity hashes in the alias registry. Permission to
  vary a residue does not mean it mutated. See docs/NYL12_LEAD_ALIASES_20261130.md.

Read the current resume note before calculations. TI1 protonation/connectivity,
measured product identities, and parameter quality are scientific requirements.

For this Nyl12 campaign, start with `./scripts/nyl12_status.sh` (or its
referenced latest JSON) and the opening sections of `docs/NYL12_EXECUTION_PLAN.md`.
Use `docs/NYL12_THROUGH_NOV30.md` as a historical index; retrieve only the
specific evidence needed for a new decision. From 1 December, prefer
deterministic checkpoint summaries and milestone/decision reviews to routine
repeated LLM monitoring, preserving scientific checks and provenance.
The initial repository import is a development snapshot; it does not certify
the existing topologies for MD or the current coordinates as optimized.

## Research efficiency

- Scope routine work to one explicit milestone: goal, evidence inputs, authorized
  host/resource/time budget, acceptance gate and stop conditions. Reserve deep
  lead-model reasoning for unresolved chemistry, statistical validity and design
  promotion. Cheap extraction or known mechanical checks use scripts first.
- Journal one declared bounded batch with intent/outcome records and its exact
  commands/results, hashes and failures; avoid a model turn per shell primitive.
  Independently gated mutations require separate records. Logging failure still
  stops dependent actions; no actions or failures may be omitted.
- Bound search and tool output. Use explicit workstream paths and summary fields;
  avoid exhaustive untracked-file listings or whole-tree status dumps across
  scientific outputs. For tracked-change summaries use scoped paths or
  `git status --short --untracked-files=no`; discover new files only where needed.
- Keep one authoritative native JSON state per run and render status views from
  it. Label static prose with its observation time; do not treat an old summary
  as current execution evidence. Never edit a running source-pinned release.
- Organize handoff by indexed workstream, host/path, parent, protocol digest,
  authorization, process/scientific states and next gate. Preserve live and
  historical run paths; no bulk moves, deletion or whole-filesystem scans for
  cosmetic cleanup. Transfer only manifest-listed artifacts with hashes.

- Manage model routing automatically; do not ask the PI to switch models for
  routine tasks. Keep the chat-selected lead for scientific interpretation.
  Prefer deterministic scripts (zero LLM calls) for established workflows.
  Use `gpt-6-luna` at High for bounded status extraction, formatting and simple
  reporting; use `gpt-6.1-sol` at Low/Medium for scoped scripting, plotting,
  tests and job preparation. Sol High is justified for difficult implementation
  or numerical-pipeline debugging. Do not invoke lead/Sol High or Ultra for routine polling.
  Escalate unresolved chemistry, changed Hamiltonians/coordinates/protonation,
  statistical validity and design promotion to the lead; do not lower checks.
  Give delegates explicit inputs, outputs, budgets and acceptance checks with
  `fork_turns="none"`. Do not duplicate reviewers or create agents for a trivial
  existing command. Record selected models/efforts and failures; an unavailable
  model requires an explicit lead routing decision, not an undisclosed fallback.
  These rules route delegates; they do not change the user's top-level model.
- Reuse validated tools and parameter releases, including the exact frozen
  dependency closure and actual CLI/import signatures; a validated script
  loading a newer mutable module is not the same qualified workflow.
  Read relevant checkpoint sections, parse large files locally, and return
  concise tables or excerpts.
  Preserve full evidence on disk rather than repeatedly loading it into chat.
- Keep JSON/JSONL authoritative and CSV for tables. Reduce prompt payloads
  before considering a new serialization format or dependency.
- Prefer focused tests for changed behavior; run the full suite for shared
  infrastructure changes or release checkpoints. Do not repeat passing checks
  without new evidence. Inspect documentation/plot edits without adding tests
  that merely mirror them. Report any unmeasured code coverage.
- Define the hypothesis, protonation, atom mapping, method and acceptance gates
  before calculations. Screen existing models before launching new campaigns.
  Keep comparisons bounded and change one variable at a time where practical.
- Distinguish job completion, force convergence, chemical retention, geometric
  acceptance and sampling convergence. MD preparation need not meet the force
  tolerance required for a stationary-point calculation.
- For reaction movies, verify the actual projection implementation/cache field,
  not its name: hard extrapolated progress is not BGP. Validate the opening
  catalytic pose separately from file/CV/checksum checks. A pooled biased US
  movie is not one kinetic trajectory; all-frame and illustrative-start modes
  must be explicit and preserve all samples. See the figure-style guide.
- Distinguish PES profiles from PMFs; an unconverged NEB maximum is not a
  validated barrier. Record all restraints, frozen atoms and proton inventories.
  Separate substrate hydrolysis from enzyme maturation/autocleavage.
- QM/MM PMFs and verified PES transition states are not prerequisites for PI
  experimental nomination based on sequence, assembly, structural and dynamic
  evidence, with expression/maturation/activity checks. Chemistry may precede
  testing if resources permit or follow improvement to explain mechanism.
  Computed barrier-improvement claims require matched, supported WT/design
  calculations; do not tune post hoc protocols to reproduce assay outcomes.
- Keep RFD3 outside the current critical path: use the existing 12 original
  MD/TS-backbone designs, the 101-position mask and four-copy sequence ties.
  Identical sequences do not require identical thermal conformations. Do not
  force exact D2 coordinates onto MD snapshots or launch RFD3 qualification
  or replacement designs. A future optional RFD3 arm requires independent
  physical-movement, assembly and chemical qualification; it is not production
  qualified. Preserve historical local remodels and failed prototypes as
  diagnostics. Multiple chain conformations do not alone establish TS compatibility.

- With consistent scissile-amide mapping, opposite catalytic Herschlag-phi
  signs identify flipped local poses. Other distances assess catalytic utility.
- Before template-guided prediction, verify actual native feature tensors,
  source-author/query mapping and omitted-position masks. Coordinate deletion
  and alignment records alone do not prove effective template visibility.
  Test all matched conditions and preserve source coordinates; see the
  27 November native-feature correction in `docs/NYL12_THROUGH_NOV30.md`.
- For current mature eight-chain/four-L4 Boltz predictions, preserve the
  established `--use_potentials --no_kernels` settings, three recycling steps,
  200 sampling steps and one sample per independent seed. Omitting potentials
  requires an explicitly labelled diagnostic; the recent omission caused a
  protocol regression under investigation. Check actual native arguments
  against working examples in enzyme-substrate-modeling/redesigner-agent.
  Preserve the approved four unguided L4 molecules: historical model30's
  single substrate and contact restraints constitute a different experiment.
  Physicality potentials do not impose exact D2 coordinates. Inspect native
  assemblies before canonicalization/Amber; retain rejected raw structures.
- Record predictor distribution origin and VCS commit (`direct_url.json` when
  present), not only version/entrypoint/checkpoint. The current Pixi Boltz
  environment is a LightningBoltz `dev-test` fork reporting2.2.1. This alone
  does not explain malformed outputs or prove a recent software change.
  Preserve exact numerical options and implementation across matched controls;
  do not call empirical sampler changes a general chemical-geometry repair.
- Before Amber relaxation, native prediction QC must include covalent backbone
  geometry and protein stereochemistry, not only sequence, chain contacts and
  interchain overlaps. Compare Cα and Thr/Ile Cβ handedness with the accepted
  crystal reference. Preserve malformed native structures and failed runs;
  optimizer convergence alone cannot validate them. Explicitly record the
  qualified diffusion `step_scale` and use the same value for WT and designs.
- For the current Nyl12 E–S design campaign, the PI-approved Boltz pose is
  **positive phi** under the unchanged projected-angle definition. Require an
  explicit `target_phi_sign=+1` and the approved reference manifest; the earlier
  assistant negative-only target was incorrect. Preserve numerical signs and
  historical analyses. Follow the PI's default protein-based active-site camera
  in `docs/PRESENTATION_AND_FIGURE_STYLE.md` for figures and movies.
- Use independent MD seeds and matched comparison protocols. Update topology
  charges and counterions for protonation changes; never change states silently.
- The historical v101 cohort preserves canonical 113, 156, 186, 221–235
  and 272–276 in all four copies, plus structural/interface protections. See
  `nyl12_sequence_protection.py` and the latest audited 101-position receipt.
  K156 is protected by the PI's latest review of NylC Lys189 mutagenesis.
  The PI's later 29 November proposal permits a separately versioned exploratory
  release of 221–229 and/or L235; retain 230–234, 113/156/186 and 272–276,
  plus all other structural/interface protections. L235 has no demonstrated
  residue-specific catalytic role. Use explicit prospective-tail profiles and
  qualify profile-aware generation/validation before new sampling; do not
  weaken legacy constants or retroactively reinterpret historical receipts.
  A mature-chain prediction does not validate precursor self-processing;
  tail-mutant nomination requires a maturation check alongside activity.
  On 30 November the PI additionally approved a bounded experimental core14
  interface-co-design arm: retain M1, 113, 156, 186, 230–234 and 272–276
  (14 positions), with 314 positions variable. Compare against the existing
  combined91 mask (237 variable positions), preserving four-copy sequence
  ties and explicit native/post-Amber assembly checks. Use its separate
  approved profile and receipts; legacy defaults and historical masks remain
  unchanged. M1 is the initiating methionine and was explicitly retained.
  Earlier K156-variable pilot
  outputs are diagnostics, not eligible candidates. Historical
  config claims about275–276 are protection policy, not mechanistic proof.
  Sequence identity and RFD3 coordinate mobility are separate. Current designs
  violating restored protections may finish as diagnostics but cannot advance.
- For local MSA searches, read `docs/LOCAL_MSA_WORKFLOW.md` first. Violet's
  working Pixi ColabFold is under enzyme-substrate-modeling and databases are
  in `/data/boltz_db`; do not infer failure from a broken global wrapper or an
  empty unrelated database directory. Native output uses the query header.
- PI MSA-scale rule (29 November 2026): for a few tens to a few hundred
  distinct Boltz protein sequences, the ColabFold MSA server is authorized.
  Larger design campaigns must use LightningBoltz with local MSA searches.
  Report distinct precursor designs and distinct mature-chain queries; reuse
  exact sequence/settings caches across seeds and identical copies. Routine
  native MSA submissions within an approved bounded cohort do not need a new
  permission question for every sequence. Qualification of the exact
  Lightning/local workflow still applies; do not silently substitute runtimes.
- WT E–S pose transfer into a design is permitted only as a bounded diagnostic
  of local accommodation. It is not the general design/modeling protocol or
  evidence of independent substrate-pose recovery. Retain unguided predictions
  and matched WT controls; a retained seeded pose does not establish affinity.
- Use scripted monitors and meaningful checkpoints, not frequent manual polls.
  Check CPU/GPU contention before stopping work; signal only verified processes.
- Default science hosts are violet and azalea. On 2026-11-22 the PI explicitly
  reauthorized geranium and tulip for the bounded 45-model LigandMPNN-variant
  validation campaign: violet/tulip predict with Boltz-2; geranium relaxes with
  Amber. This supersedes the earlier two-host restriction for that campaign.
  Aster and other workstations still require renewed PI authorization.
- Pass Amber engine input/output filenames relative to its explicit working
  directory and validate each filename argument is shorter than 256 bytes.
  PMEMD silently truncates longer names; an OPEN failure is an orchestration
  error. Keep absolute original paths and hashes in provenance, using local
  input aliases when needed. Never overwrite a failed attempt to repair paths.
- Before any Amber GPU launch, read `docs/AMBER_WORKSTATION_RUNTIME.md`.
  Azalea's Blackwell GPUs require the already validated CUDA-12.8 executable
  `/data/jpc/code/pmemd26_blackwell_build_20261005/pmemd26_src/build_sysgcc_cuda128_v2/src/pmemd/src/pmemd.cuda_SPFP`.
  The generic `/data/jpc/code/pmemd26/bin/pmemd.cuda` works on Violet's Ada GPUs
  but fails on Azalea with "no kernel image is available". Existence, `ldd`
  success and an idle GPU do not establish CUDA architecture compatibility.
  Recover the exact successful host-specific command, hash and environment;
  never rediscover this by launching another generic-binary campaign.
- For new deacylation diagnostics, the PI's 29 November preference is bsd-a100,
  because another user is using Geranium. Use audited idle CPU cores on the DGX,
  existing validated runtime and /home/jpc/code or /home/jpc/projects paths;
  preserve existing relay workers and the standing maximum of two GPUs.
- Geranium and tulip are shared: use both simultaneously
  only for work expected to finish within a few hours. Before each launch,
  verify that nobody else is
  using the proposed host (sessions, CPU/GPU processes and queued work), not
  just that a GPU is idle. Ask the PI when availability or duration is unclear.
- Keep pathways in their existing logical directories, preserve immutable
  inputs, and record continuations clearly. Archive obsolete data in `clutter`.
- Preserve references, negative results and decision rationale for publication.
  Numerical derivative or installation-wide checks need a specific diagnostic
  reason; prioritize validation of our custom code and scientific inputs.
