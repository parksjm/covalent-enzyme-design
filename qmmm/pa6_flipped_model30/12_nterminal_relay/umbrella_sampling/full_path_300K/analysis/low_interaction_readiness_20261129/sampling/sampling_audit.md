# Native relay sampling audit

| Group/host | N | Accepted ps/history | Retained ps/history | Live | Current raw production ps | Common 10 / 15 ETA EST |
| --- | ---: | --- | --- | ---: | --- | --- |
| late_direct_qdel_controls_azalea@azalea | 4 | {5.0: 4} | {0: 4} | 4 | [8.4, 8.5] | 2026-11-29 17:19 / 2026-11-29 19:20 |
| bridge_direct_qdel_controls_azalea@azalea | 16 | {5.0: 16} | {0: 16} | 16 | [7.45, 8.55] | 2026-11-29 17:42 / 2026-11-29 19:42 |
| confined_direct_qdel_controls_azalea@azalea | 4 | {5.0: 4} | {0: 4} | 4 | [7.95, 8.1] | 2026-11-29 17:30 / 2026-11-29 19:31 |
| joint28@azalea | 4 | {0: 4} | {0: 4} | 4 | [0, 0] | 2026-11-30 00:35 / 2026-11-30 02:43 |
| main57@azalea | 57 | {100.0: 57} | {95.0: 57} | 0 | [100.0, 100.0] | — / — |
| activation_grid33@violet | 33 | {30.0: 33} | {25.0: 33} | 0 | [30.0, 30.0] | — / — |
| old_targets4@violet | 4 | {30.0: 4} | {25.0: 4} | 0 | [30.0, 30.0] | — / — |
| geranium_mixing6@geranium | 6 | {30.0: 6} | {25.0: 6} | 0 | [30.0, 30.0] | — / — |
| reactant_boundary6@geranium | 6 | {30.0: 6} | {25.0: 6} | 0 | [30.0, 30.0] | — / — |
| attack_tail@geranium | 12 | {30.0: 12} | {25.0: 12} | 0 | [30.0, 30.0] | — / — |
| delivery_support_extension@geranium | 4 | {30.0: 4} | {25.0: 4} | 0 | [30.0, 30.0] | — / — |
| joint28@verbena | 16 | {0: 16} | {0: 16} | 16 | [0, 0] | 2026-11-30 04:04 / 2026-11-30 07:15 |
| joint28@bsd-a100 | 8 | {0: 8} | {0: 8} | 8 | [0, 0] | 2026-11-30 12:02 / 2026-11-30 17:54 |

Verified accepted-stage steps plus current printed NSTEP, divided by campaign elapsed wall time from first native process.json started_utc. If current stage has no first printed counter yet, its unknown progress is explicitly bounded below by zero; completed stages still determine conservative throughput. Includes excluded ramps/equilibration, stage startup and processing overhead. Sustained-rate projection; future acceptance and analysis time additional. No convergence ETA.

Native 122-history pool now has 140,800 retained frames; collector baseline stays frozen at 139,200. First 5 ps production discarded exactly once per history. All durations come from accepted native receipts, not directory labels. Live-tail checks do not replace complete electronic-history acceptance. No jobs or scientific configurations changed.
