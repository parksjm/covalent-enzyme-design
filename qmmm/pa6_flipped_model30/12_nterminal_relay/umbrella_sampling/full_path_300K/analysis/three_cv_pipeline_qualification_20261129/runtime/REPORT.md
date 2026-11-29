# Verbena native runtime qualification — 29 November 2026

## Accepted scope

Verbena is qualified to execute the copied serial AmberTools26 Sander Hamiltonian
and the native three-CV DUMPAVE/trajectory output used by this campaign.
No production simulation was launched by this qualification. The canaries and
benchmarks are excluded from all PMF datasets and establish no sampling convergence.

- Python: `/data/jpc/projects/covalent-enzyme-design/.venv/bin/python`, system CPython 3.12.3.
- Project: `/data/jpc/projects/covalent-enzyme-design`; locked `uv sync --frozen` succeeded.
- Amber: `/data/jpc/code/ambertools26/venv/bin/sander`.
- Explicit environment: `AMBERHOME=/data/jpc/code/ambertools26/venv`,
  `LD_LIBRARY_PATH=/data/jpc/code/ambertools26/venv/lib`,
  `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`.
- All `ldd` dependencies resolved. Full installed Python payload was not copied;
  only Sander, native libraries and Amber parameter data were transferred.
- Executable and all sixteen used CHON 3ob-3-1 SKF file hashes match Violet.

## Cross-host full Hamiltonian and bias

`crosshost_acceptance.json` compares exact copies of the four previously accepted
zero-step inputs against frozen Violet outputs. For all four cases, every printed
Etot, EPtot, RESTRAINT and DFTBESCF value agrees exactly. All 104,922 × 3 native force
components agree exactly in each case (maximum absolute difference 0).
The isolated biased-minus-zero force arrays also agree exactly for both HG histories.
This passes the original 0.00011 kcal/mol energy and 0.003 kcal/mol/Å force tolerances.
Input chemistry, proton inventories, DFTB3 settings and frozen-atom selection did not change.

## Native dynamics observable canaries

Each opposite-HG seed ran 100 steps at 0.0005 ps with coefficients 25/50/25 and
centers equal to its measured q_acyl/q_act/q_del. Existing production helpers
`_read_native_features`, `_read_dumpave(cv_count=3)` and `_native_bias_records`
validated all nine interior output records of each ten-frame trajectory.
Native CV precision plus NetCDF serialization bounds are retained in
`canary_acceptance.json`; no tolerance was relaxed.

| Seed | SCC steps | Instantaneous T (K) | Native 3CV interior records | Max CV error (Å) | Max native-CV/coordinate bias error (kcal/mol) |
|---|---:|---:|---:|---:|---:|
| original | 100/100 | 290.35–298.14 | 9/9 | 0.000496956 | 0.006492 |
| late | 100/100 | 293.90–300.56 | 9/9 | 0.000451897 | 0.004503 |

The final frame has no native DUMPAVE record, matching the existing qualified
production contract. The startup native CV record also matches the exact seed.
The accepted bias is the sum evaluated from the three independent native DUMPAVE
CVs and checked against the coordinate-derived analytic sum. Every SCC step 1–100
converged without recovered trials, fatal markers or electronic-temperature changes.

An initial extra check paired MDOUT RESTRAINT with the same-numbered trajectory
frame. That unsupported clock pairing failed and is preserved in
`canary_same_nstep_mdout_pairing_rejected.json` and
`analyze_canaries_same_nstep_attempt01.py`. It is not a claim about an altered
Hamiltonian or a valid MDOUT/coordinate energy comparison. No exact one-step offset
is asserted without an independent per-step diagnostic. The accepted observable
gate uses the established DUMPAVE clock; native zero-step energy/full-force parity
independently qualifies the energy function.

## Throughput benchmark

The authorized 16-versus-28-copy benchmark runs 20 steps per exact same canary seed
with one native thread per process. It records each process's SCC history and
initialization-excluded final ten-step timing plus total batch throughput. Results
are retained under the remote `qualification/runtime/throughput_benchmark_attempt01`.
The lead owns production placement and launch.

## Verification and provenance

Native zero-step probes, two 100-step canaries, source compilation and targeted
Ruff checks were run. No production code or dependency declarations changed.
New artifact-script test coverage was not measured. Remote tmux launcher command,
status, environment, source/input hashes and logs are copied into the retained
`remote_native_attempt01` and `remote_canaries_attempt01` evidence. Full parameter
identities are in `runtime_expected_sha256.json`; source copies remain immutable.

### Completed throughput result

| Concurrent copies | Batch wall (s),20steps each | Aggregate steps/s | Median steady final10step (ms/step) | Native processes |
|---:|---:|---:|---:|---:|
| 16 | 23.883 | 13.399 | 1080.49 | pass |
| 28 | 46.291 | 12.097 | 1774.41 | pass |

All44nativeprocesses completed20steps with accepted SCC histories. The28copy batch gives 9.7% lower aggregate throughput than16copies on this bounded fixture. These single short batches characterize hardware contention; they do not predict sampling quality or justify statistical convergence. Root chooses final placement; no production started here.
