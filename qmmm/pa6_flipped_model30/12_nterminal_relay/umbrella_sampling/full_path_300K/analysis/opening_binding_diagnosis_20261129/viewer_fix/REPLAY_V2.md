# Repeatable qualified viewer replay

Use correct_viewer_replay.py; v1 correct_viewer.py and every published payload/provenance byte remain unchanged. V2 imports the exact qualified v1 transformation functions. Only the explicit known evidence paths are routed into a new evidence directory. Qualified reference/fixture paths always remain SOURCE_DIR. Unknown paths, reused directories, relative directories, and overlapping evidence/output directories fail explicitly. Replay prepares/verifies a bundle and never updates current.

Example (from repository root, substitute distinct NEW absolute output/evidence paths):

```bash
PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 .venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/viewer_fix/correct_viewer_replay.py \
  --release-config /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/viewer_fix/approved_release.json \
  --approved-config-sha256 3467a189a82f6600a484b34f31edf302bb3096ddce561ed11dbd3f60323e9453 \
  --source-bundle /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/vmd_progress/verified_relay_main100_supplement30_controls10_20261129_evening \
  --true-frame-cache /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest_refresh_20261129_1800/reactive_support/frames.npz \
  --candidate-metrics /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/opening_binding_diagnosis_20261129/movie_audit/bound_ES_reference_candidates.json \
  --candidate-row 130299 --expected-initial-frame 29 \
  --output-directory /ABSOLUTE/NEW/payload \
  --evidence-directory /ABSOLUTE/NEW/evidence
```

10 focused tests pass, including two separate evidence directories, immutable source hashes, source-change rejection, and CLI forwarding. Ruff/help pass. V2 statement coverage is 98% (66 statements, 1 missed). The 660 MB transform was not repeated for this context-only wrapper; exact qualified source equivalence and the earlier complete payload/Tcl/pull validation remain the transformation evidence. Native VMD rendering is still unavailable.
