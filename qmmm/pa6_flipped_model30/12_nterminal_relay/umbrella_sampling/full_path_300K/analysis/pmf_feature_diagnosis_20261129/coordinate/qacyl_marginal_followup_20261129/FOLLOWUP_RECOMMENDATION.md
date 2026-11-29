# Direct q_acyl marginal: interpretation and recommendation

The existing physical bond-exchange coordinate `q_acyl=d(C,N_sub)−d(C,OG1)` is a clearer compact reporter than folded hard arclength. **Use it alongside the two physical charts and HG1-owner partitions; it is not qualified as a sufficient reaction coordinate or a converged kinetic-barrier estimator.**

All 135,200 observations / 122 histories and their unchanged global MBAR weights are retained in fixed 0.10 Å bins from −3.0 to +2.2 Å, with zero overflow. The explicit 300 K reference is `F(q)=−kT ln[p(q)×0.10 Å/P_ES]`, with the same operational contact/proton E–S mass `P_ES=.07326009921545824`. JSON preserves unsupported bins as null. No smoothing, new MBAR fit, transferred CI or MD was performed.

The descriptive maximum between the modal E–S (−1.65 Å) and delivered-contact (+1.85 Å) bins is **25.617716 kcal/mol at q_acyl=+.25 Å**. It is not a validated barrier and cannot be numerically compared with legacy s heights as barrier improvement.

| q_acyl bin, Å | F, kcal/mol | Weight ESS | Largest frame | N_term / N_sub HG1-owner fractions |
| --- | ---: | ---: | ---: | ---: |
| +.15 | 24.9924 | 196.60 | 3.03% | 100.00% / 0.00% |
| +.25 | 25.6177 | 39.18 | 14.21% | 98.17% / 1.83% |
| +.35 | 23.7568 | 1.40 | 84.27% | .82% / 99.18% |
| +.45 | 15.7021 | 1.72 | 74.95% | approximately 0% / 100% |

The decline integrates a change in HG1 ownership and extremely sparse weighted support. Between +.25 and +.35 Å, weighted median q_del changes from −.803 to +.370 Å; q_act changes from 1.255 to .767 Å. The unconditional N_term-owner partition continues to rise after the total marginal declines as N_sub ownership dominates. No bin has two owners each above the predeclared 10% heuristic, but this cannot establish a single equilibrated route: minor branches are nonzero and the dominant postmaximum branch has approximately one effective weighted observation. Initial proton activation can occur while q_acyl remains in the reactant range, so a bond-exchange marginal can also integrate that step away.

These low-ESS bins do **not** establish a previously absent q_del bias. Exact dominant native observations from existing direct (q_acyl,q_del) umbrellas are:

- **+.35 bin:** `main57/delivery_full_011`, production91.40ps, native `21_production_5ps/raw_features.csv` frame28, q=(.374561,.769555,.410342) Å, HG1 nearest N_sub,84.27% bin weight. Original center=(.412268,−.095944) Å; actual native own-bias energy6.43422kcal/mol.
- **+.45 bin:** `main57/delivery_full_012`, production93.25ps, native `21_production_5ps/raw_features.csv` frame65, q=(.474979,.540367,.765373) Å, HG1 nearest N_sub,74.95% bin weight. Original center=(.451214,.042167) Å; actual native own-bias energy13.07632kcal/mol.

The top four native frames per bin, exact CSV paths/hashes, frame/time, q values, physical distances, original bias centers, native evaluated energies and independent computed bias/error bounds are retained in `dominant_marginal_native_frames.json`. Amber's central potential convention is `rk*(CV−center)^2`, without1/2. This supports **projection integration plus sparse reweighted conditional support within existing direct-q_del umbrellas**, not an automatic new campaign or proof of a novel physical gap.

Native HG1=13917, OG1=13916, N_term=13905 and N_sub=19929. Existing native ownership is nearest eligible heteroatom, without a bond-length threshold. All native owners agree with the nearest of those three donors. Separately reported resolved-owner populations require closest distance<1.3 Å and next-donor margin>.15 Å. Ownership and contact cutoffs do not certify bond order or metastability.

Recommended next use: keep this direct marginal and unconditional owner partitions attached to both complete physical charts; reassess the same fixed grid after the already approved additions return. Do not expand jobs from this marginal alone. Subsequently obtain a matched global-refit bootstrap that recomputes E–S mass in every draw, and require source-lineage/temporal agreement across the transfer corridor before quoting a quantitative barrier.

Artifacts: `physical_qacyl_marginal.png/.pdf` (marginal, native-owner fractions, conditional q_act/q_del spreads and support), `physical_qacyl_owner_branches.png/.pdf` (unconditional partitions with identical global/ES normalization), JSON/NPZ raw curves and all source-history fractions. Both isolated one-CPU tmux jobs completed exit0 with source/input hashes and environments retained. Ruff passed; existing numerical-helper tests have100% coverage and instrumented actual followup analysis has95.18% coverage. Figures were inspected visually. Previous accepted coordinate artifacts are unchanged.
