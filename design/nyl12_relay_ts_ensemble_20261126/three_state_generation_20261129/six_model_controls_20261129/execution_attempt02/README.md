# Corrected native-only execution attempt02

The direct PI-approved six-model queue is live in tmux `nyl12_controls6_upstream_attempt02_20261129`. Official upstream native MSA preparer PID1114027 was observed with the required `--request` flag. WT server queries completed; relay20261129_22 was submitted and pending at the startup checkpoint. No completed prediction or design improvement is claimed. Native results follow per-case QC and first-WT progression gates.

Attempt01 failed native argparse with exit2 before any external query because the dispatcher omitted `--request`. Its source, command, logs and release remain preserved. Attempt02 changes only the request CLI flag and attempt paths; no sequence, chemistry, weights or sampler setting changed. A test exercises the actual unchanged MSA preparer argparse entrypoint, accepting `--request` and rejecting the former positional call. Six corrected-dispatch tests pass with81% coverage;13 input tests and actual legacy WT native-QC replay remain qualified.

One idle Violet GPU0, two CPU threads, nice15, finite resource/global/process-tree limits, at most six native predictions; first fresh WT must pass native physical QC before the remaining five. Amber and MD remain held. Approval permits the specified external MSA submission and predictions; it does not automatically authorize public novel-sequence publication.

Safe nonsequence additions for root staging: this README, source/dispatch_controls.py, source/test_dispatch_controls_attempt02.py, coverage.json and startup_acceptance.json. Raw candidate queries/YAMLs/configs/MSAs/prediction outputs remain outside that list.
