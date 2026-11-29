# Retained-product pre-deacylation hydration audit — 29 November 2026

Snapshot: **21:36:55 UTC / 16:36:55 EST**. Authoritative extraction: [audit.json](audit.json),
with copied native receipts/reports under [source_proofs](source_proofs/) and
[source hashes](source_manifest.json). No MD was launched, stopped, extended or altered.

## Completion and actual sampling

| History | Accepted horizon | Shared prefix | Distinct additional sampling | Current native state |
|---|---:|---:|---:|---|
| Original | 101 ps | — | 101 ps, including 1 ps heating | Completed; `completed_101ps_review_required`, ended 29 Nov 09:01 UTC |
| Replica 02 | 31 ps | 26 ps | 5 ps (`extend_05`) | `extend_06` active, PID 1027528; subsequent 07–09 prepared |
| Replica 03 | 46 ps | 41 ps | 5 ps (`extend_08`) | `extend_09` active, PID 1034754; subsequent 10–12 prepared |

**111 ps distinct accepted trajectory, of which 110 ps is the nominal 300 K stage**;
2,221 distinct saved frames including the original endpoint, saved every 0.05 ps.
Adding branch horizons would give 178 ps and double-count 67 ps of shared prefixes.
Both replicas target 25 ps of new sampling each; only 5 ps each is accepted so far.
Their current blocks had each reached 2,000/10,000 steps (approximately 1 ps additional,
unaccepted) when inspected. Partial blocks are excluded from geometry statistics.
Branch trajectories have different thermostat seeds but share starting configurations;
these are not three independently equilibrated hydration ensembles.

The two original workers began 26 Nov 22:03 UTC. Pause/resume actions exist in the
journal on 27 Nov. Their preceding native segments finished 29 Nov 19:51/19:57 UTC;
new child engines started 19:53/19:59 UTC in the **same original worker lineages**.
Current `/proc` working directories, executable paths, start times, `RN+` states,
99.9% CPU and native step counts establish active sampling, despite the older
`CURRENT_JOBS.md` paused description. This audit does not infer or change authorization.
See [process proof](native_processes.txt) and native mdinfo snapshots.

## Attacking-water result

Every accepted segment already appears in its existing geometry analysis. All
28,245 waters were screened in each analyzed frame using periodic minimum-image
geometry. The established annotation is **Owater–Cacyl ≤3.5 Å and
Owater–Cacyl–Ocarbonyl 95–125°**. The existing hydrogen-bond annotation uses
donor–acceptor ≤3.5 Å and donor–H–acceptor ≥135°.

**Zero near-attack water observations in 2,221 distinct saved frames; zero observed
persistence.** This is a sampled observation, not a converged probability or proof
that hydration is impossible. The exterior outside the original 4,165-atom/12 Å
movable region remains fixed.

| Distinct sampling | Best O–C (Å) | Angle (°) | Water / O / H atom IDs, all 1-based | Exact native source |
|---|---:|---:|---|---|
| Original | 3.94358 | 80.081 | WAT23286 / 85435 / 85436,85437 | `extend_17/trajectory.nc`, frame 84, 90.2 ps; combined index 1804 is 0-based |
| Replica 02 added interval | 5.26994 | 42.903 | Same water | `replicas/replica_02_from_26ps_extend04/extend_05/trajectory.nc`, frame 92, 30.6 ps |
| Replica 03 added interval | 5.20198 | 55.150 | Same water | `replicas/replica_03_from_41ps_extend07/extend_08/trajectory.nc`, frame 40, 43.0 ps |

Paths above are relative to
`qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance/`.
Replica 03's report-wide 4.939 Å minimum at 30 ps belongs to its borrowed prefix,
not its new independent interval.

At the original best frame, water O···Nalpha = 6.941 Å, H···Nalpha = 7.296 Å,
and O–H···Nalpha = 64.71°. For Asp272: 7.586 Å / 7.676 Å / 81.05°;
for Asp274: 9.857 Å / 10.197 Å / 66.69°. None supplies an attacking-water/base
hydrogen-bond geometry. Acyl C–OG1 = 1.318 Å and C–leaving N = 4.437 Å there.

## Chemical and force acceptance

The starting acylenzyme endpoint independently passed its force criterion:
maximum gradient 9.5092e-6 hartree/bohr, with accepted electronic history.
It is not a verified saddle or formal IRC endpoint. Accepted MD blocks pass
native completion/SCC, temperature, frozen-exterior/box and acyl-retention gates;
their receipts explicitly retain `sampling_converged=false`. MD force convergence
is not a stationary-point acceptance requirement.

The model retains all 104,922 atoms and the entire amine-ended PA6 fragment,
98 real QM atoms, eight link atoms, DFTB3 QM charge −2, both Asp anions and neutral
catalytic Nalpha NH2. The transferred HG1 remains on the leaving amine. At the
best original frame Nalpha–H1/H2 = 1.017/1.031 Å and leaving N–HG1/HN =
1.027/1.002 Å; OG1–HG1 = 5.225 Å. The acyl C–OG1 bond spans 1.257–1.442 Å
over original saved frames. All approaching waters remain **MM**, including
WAT23286; their current trajectories cannot establish QM attack or proton transfer.

Two legacy report limitations are explicit: its criteria text calls Nalpha
protonated although the accepted current inventory is NH2; its topology-bond-derived
leaving-N hydrogen list contains HN but omits the transferred HG1. The independent
native-coordinate checks in this audit include HG1. Original reports are preserved.

## Existing automatic follow-ons and next bounded decision

The original 51 ps and 101 ps queues finished and intentionally require review;
they are not stalled native jobs. The two active replica workers automatically
run their already prepared remaining blocks, refreshing analysis after each accepted
block. They hold on a near-attack candidate, failed native/scientific gate or failed
postprocessing; successful 25 ps completion ends at `completed_25ps_review_required`.
There is no automatic QM-water promotion or deacylation reaction job.

1. Preserve the present jobs and review their final distinct added intervals when
   the existing bounded replicas finish. No further hydration extension is justified
   automatically by the current zero-candidate result.
2. If a candidate appears, retain exact native frames and repeated/persistent water
   identities and both attack/base geometries. If none appears, separately propose
   a bounded solvent-entry diagnostic (including sensitivity to the fixed 12 Å
   exterior) before a new campaign; do not manufacture a reaction-ready seed from
   the 3.944 Å/80.1° closest approach.
3. For a qualified candidate, promote its intact neutral H2O to QM: 98→101 real QM
   atoms, expected unchanged −2 charge/eight links for that promotion alone. Audit
   atom/electron counts, the full-system charge and counterions, all reactive atoms
   inside QM, link cuts and flexible QM hydrogens. Retain the amine product and the
   existing total proton inventory: Nalpha NH2, leaving amine HG1+HN, two Asp anions,
   neutral entering water. Any alternative protonation is a separately specified
   matched hypothesis, never a silent substitution.
4. Reoptimize and audit the expanded-QM covalent acylenzyme plus water, including
   acyl retention, proton state, electronic and force acceptance. Only then define
   a bounded water-attack/proton-transfer test using a consistent Hamiltonian,
   topology, exterior and composition. An approach geometry supplies no viable
   barrier, PMF or verified deacylation transition state.

Verification: extraction completed in persistent tmux using `uv run --no-sync`;
Ruff lint and formatting passed. Numerical consistency checks confirmed 111 ps,
2,221 distinct frames, two native engines and zero candidates. No production code
changed; pytest and code coverage were not run/measured for this evidence extraction.
