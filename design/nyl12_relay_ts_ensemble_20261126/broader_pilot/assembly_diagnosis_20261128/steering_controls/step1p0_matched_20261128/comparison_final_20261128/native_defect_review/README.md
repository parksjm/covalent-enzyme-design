# Independent native defect review

Gemmi 0.6.5 independently reads the two raw design07 CIFs. Explicit scalar triple products and named-atom distances reproduce all gate violation counts exactly; no project parser or gate is imported. No duplicate atom keys occur. Crystal alpha/Thr/Ile volumes have positive signs under the same named order. See `independent_review.json` for coordinates, raw hashes, requested C–O examples and installed package origin.

These severe native covalent distortions and nondegenerate negative centers are genuine coordinate defects, not an Ile/Thr name-order artifact. They do not establish stable alternative stereoisomers or enzyme biology. Previous inventory/clash/pose screens did not comprehensively certify covalency and stereochemistry. No version-specific or guidance causal claim is supported by this review.

The installed fork is not established as new: the lead verified June 26, 2026 metadata mtime and unchanged earlier main/diffusion/potential hashes. It may have been used historically; provenance does not identify defect cause.

`main.py:1367` seeds before `process_inputs` (1469), with no later explicit reseed before `trainer.predict` (1649). Inference features use a separate local NumPy RNG seeded 42 (`inferencev2.py:271–273`). Therefore fresh versus staged preprocessing could alter intervening global RNG consumption; that possibility is not demonstrated causality or proof that Torch draws differ.
