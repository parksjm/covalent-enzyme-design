# Nyl12 PA6 progress — 29 November 2026

The editable current deck is `Nyl12_PA6_progress_20261129.pptx`; the PDF and
`rendered/contact_sheet.png` provide complete previews of all 29 slides.
`slides.json` is the authoritative, reviewed narrative and speaker-note source.
`build_deck.py` and frozen helpers in `evidence/build_source/` reproduce layout.

Build from the repository root with:

```bash
bash docs/presentations/nyl12_progress_20261129/rebuild.sh
```

The script uses existing offline uv caches and LibreOffice, archives a previous
build in central `clutter`, generates the actual America/New_York build date,
and rerenders every slide. It does not rerun MD, MBAR, or prediction. Earlier
November decks and all raw scientific artifacts are preserved.

The PMF is the exact 122-history, 139,200-frame freeze accepted at 14:24 EST.
It is deliberately point-only: the matching 200-refit confidence intervals were
still computing at the source freeze. No older intervals are borrowed. The
large-format PMF source and original source plot are both retained. To prepare
a future CI edition, first qualify the exact freeze's `uncertainty_acceptance.json`
and bootstrap source identity, then make an explicitly reviewed new edition;
never attach an earlier band or modify the released deck during a download.

This edition distinguishes early proton activation, the local hard-projection
artifact, endpoint compression and unresolved branch mixing. Three provisional
reactive states can support a bounded input-qualified LigandMPNN pilot without
claiming a verified saddle or converged kinetic barrier. No design has demonstrated
improved activity. LigandMPNN input qualification and predictor replacement
qualification are separate checks.

`input_inventory.json` records scientific/source identities. Build receipts hash
all embedded figures and the final deck. `quality_checks.json` records actual
render review. `evidence/initial_prepare_sources.py` preserves only the initial
bootstrap history; subsequent scientific review is incorporated in `slides.json`
and this bootstrap is not the build entry point.
