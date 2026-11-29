# Notification trace (2026-11-29 18:00 EST)

The latest located message is a `completed` notification for the BSD101QM
nonreactive baseline under `qmmm/pa6_flipped_model30/13_deacylation_pilot/`.
The collector recorded completion at 22:55:07Z. Native exit was 0 and SCC
history plus chemical/proton retention passed, while force optimization did
not converge. Acceptance remains `completed_review_required`; this is not a
converged stationary point or reaction-path result.

`mechanism-agent notify` handled email submission only. Its CLI exited 0 and
the receipt says local MTA accepted the submission; inbox delivery is not
confirmed. The collector records zero LLM calls, no native dispatch and no
retry. QM/MM execution and the six-model redesign workflow use the retained
standalone Nyl12 scripts/dispatcher; this watcher did not start a Nemotron
server. The specified low-interaction `run_release02/notifications` directory
was absent.

At the 22:56:49Z status checkpoint, `direct_collector=watch_deadline_reached`
means its watcher reached its deadline; it is not evidence that the native job
stopped or failed. The six-model MSA process exited 0; its dispatcher remained
running. Three prediction receipts had completed (WT seeds 1/2 and relay04
seed 1); no Amber launch was recorded.

See `summary.json` for the compact receipt fields and exact evidence paths.
