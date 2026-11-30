# Nyl12 research presentation — 30 November 2026

New immutable dated export based on the 29 November presentation; the prior
presentation and original scientific artifacts remain unchanged.

The 30-slide narrative preserves motivation, methods, mechanism proposals and
sequence-design context. Slide 26 distinguishes the PI-approved M1-preserving 14-fixed/314-variable
interface co-design arm (native preflight passed; pilot queued) from the historical four masks.
Slide 27 uses the 30 November four-mask pilot and
its frozen morning comparison (39 accepted Amber models; WT 8/8 versus
tail_43 and tail_44 7/8 Tier A/B site instances). Native confidence is lower
for those design leads; activity and maturation remain unproven. Slide 19 is the canonical 174-history / 151,200-frame
smooth BGP PMF point estimate. Slides 21–24 separately show directed MBAR
overlap, measured physical window medians, chronological-half MBAR fits and
bin-local weight ESS. Slide 20 explicitly identifies the 29 November projection
comparison as historical evidence. Full provenance and qualifications are in
speaker notes; exact numeric snapshots are under `evidence/relay_20261130`.

The matching uncertainty run was still computing at the frozen observation
2026-11-30 14:24:19 UTC (57/200 refits; zero disconnected). No prior uncertainty
band is reused. This deck makes no convergence or kinetic activation-barrier
claim. Statistical intervals, once accepted, require a new reviewed export.

`build_deck.py` and frozen helper modules reuse the qualified python-pptx 1.0.2
report environment; no production dependency was added. The workspace document
runtime discovery tool was unavailable. `plot_relay_panels.py` renders numeric
snapshots directly; it does not crop panels from existing figures or run new
scientific fits. `prepare_deck.py` records the authoring transformation; rerunning
it intentionally fails if the frozen evidence directory already exists.

To rebuild from frozen inputs into a separate destination, run from repository
root with the existing report environment:

```bash
uv run --offline --no-project --with python-pptx==1.0.2 python docs/presentations/nyl12_progress_20261130/plot_relay_panels.py
PYTHONPATH=docs/presentations/nyl12_progress_20261130/evidence/build_source uv run --offline --no-project --with python-pptx==1.0.2 python docs/presentations/nyl12_progress_20261130/build_deck.py --source docs/presentations/nyl12_progress_20261130/slides.json --output /tmp/Nyl12_rebuilt.pptx
```

`review_initial` preserves the initial November 30 export as a diagnostic.
`render_review_corrections.json` records the reviewed final corrections.
`slides.json` is the authoritative final reviewed content; `prepare_deck.py`
records the initial authoring transformation before those corrections.

The qualified builder generates the actual America/New_York build date; rebuilding
on a later date updates the cover/footer, while frozen observation dates remain.
