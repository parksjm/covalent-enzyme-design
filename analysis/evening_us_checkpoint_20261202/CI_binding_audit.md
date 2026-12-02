# Relay204 CI binding audit

The result is a new204-history conditional bootstrap, not a copied192-history CI. The premise of exact peak equality was incorrect: old192 bin27 bounds are25.884496367489277–26.566526805351323; new204 bounds are25.88449624541966–26.5665266486602 kcal/mol.

Only the fixed-reference bin0 has identical BGP limits (1/40 bins). Across200×40 BGP replicate values,207/8000 are exactly identical; other values differ by up to1.3767 kcal/mol. New inputs retain the exact192-history baseline prefix and append12×200frames; their point/pool hashes match the CI-ready binding. Pinned collector recomputes204-state point parity, then performs200 global MBAR refits resampling100-frame/5ps chunks within every one of204lineages, including both chunks of each new history. The stable seed sequence preserves original-prefix draw choices; new12 choices are appended.

The new late sampling has little influence on this peak, but its confidence limits change beyond seven decimal places;39/40BGP bin intervals change. This is conditional uncertainty and does not establish sampling convergence. No statistical refit, dynamics or source change was performed.
