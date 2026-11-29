# bsd-a100 native qualification — 29 November 2026

Qualified for eight CPU-only histories on physical cores 2–9, same NUMA domain 0;
no production launched by this qualification. Initial free disk 28.57 GB; after
staging 27.61 GB. Retain 15 GB free reserve; root owns production stage guards.
Other users’ processes and affinities were inspected and left untouched.

The first attempt stopped before any Sander execution because host BLAS/LAPACK
libraries were missing. Failed evidence is retained in `failed_attempt01`.
The lead authorized copying Violet’s exact existing resolved netlib BLAS/LAPACK
3.12.0 files into the isolated Amber runtime. No OpenBLAS dependency was present
in that Violet closure. Hashes are retained in
`runtime_extra_dependencies_sha256.json`. All repaired native dependencies resolve.

Attempt02 closed successfully at 21:02:00 UTC. The executable plus all sixteen
used 3ob-3-1 SKF hashes match Violet. All four zero-step energy and complete
104,922×3 force-array comparisons match exactly (maximum force difference 0),
including both physical Hamiltonian and isolated biased-minus-zero forces.
The original 0.00011 kcal/mol energy and 0.003 kcal/mol/Å force tolerances passed.
No illegal instruction occurred on AMD EPYC 7742.

Two exact opposite-HG seeds ran 20 steps, dt=0.0005 ps, coefficients25/50/25,
measured seed centers, output stride5. Existing production helpers validated
three independent DUMPAVE CVs against box-aware NetCDF coordinates and summed
analytic bias within original serialization/quantization bounds. No MDOUT
same-NSTEP energy pairing is claimed. Final frames lack DUMPAVE records under
the qualified native timing contract. Canaries are excluded from PMF datasets.

| Seed | SCC steps | Interior3CV records | Instantaneous T(K) | Max CVerror(Å) |
|---|---:|---:|---:|---:|
| original | 20/20 | 3/3 | 292.07–295.56 | 0.000464627 |
| late | 20/20 | 3/3 | 298.42–300.56 | 0.000458281 |

`production_runtime_pins.json` records all seventeen science identities and explicit
one-thread CPU environment. `cpu_selection.json` retains sampled utilization,
physical siblings, NUMA topology and other-user CPU affinities. The frozen uv
Python3.12 environment succeeded. Artifact Ruff checks passed; script coverage
was not measured. This qualification establishes runtime/observable readiness,
not sampling convergence. Root controls production staging and launch.
