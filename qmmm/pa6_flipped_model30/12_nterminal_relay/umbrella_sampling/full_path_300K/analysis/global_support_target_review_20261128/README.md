# Global support review, 28 November 2026

Authoritative primary checkpoint: checkpoint_062_main80ps_supplement43.
All 60 bins use accepted s_bin_edges, -0.25 to 1.25, width 0.025.
Eleven populated bins fail ESS<20 or largest-frame>10% or dominant-history>80%; see audit.json.
The principal new core weakness is s=0.7625/0.7875, beyond the E–S gap addressed separately.

## Approved scope revision

The lead explicitly superseded provisional native3CV centers with qualified native2CV restraints:
(q_acyl,q_act)=(0.75,1.30),(0.85,1.10), k=25 kcal mol^-1 A^-2, two source histories each.
q_del is unrestrained and monitored, together with all tracked proton owners. Suggested q_del=.40/.50 were seed-selection diagnostics only.
The own source snapshot is byte-identical to qualified production source; no production module changed.
Provisional3CV edits are preserved with .provisional3cv_diagnostic suffix, never imported or launched.

The four full-coordinate seeds were extracted with one CPU using retained extract_delivery_seeds.sh;
inputs and cpptraj logs are under seeds/. All four reproduce the exact accepted raw-feature coordinates.
Topology atom19929 is substrate P6I:N, atom13905 is THR:N, atom13916 THR:OG1, atom13917 THR:HG1.
No topology charges, proton inventory, coordinates or physical Hamiltonian were changed.
New histories receive fresh independent velocity seeds; paired source coordinates are from different upstream delivery windows.
The .5375 feature has ESS76.17, max-frame10.67%, historyESS2.86; adjacent bins have ESS686/1043/1848 and native A030-A031 overlap.197.
Continue existing histories there before adding placements.
Projection s>1 is beyond the reference endpoint; low coverage at1.0875 does not alone warrant additional chemical-path windows.
No MD launches, stops or new production dependencies were performed by this review.
