# Three fixed initialization/transient stress fits

Run exactly the three predeclared global-MBAR selections in `selection.CASES`: remove two supplemental original-start histories; remove two supplemental late-start histories; or trim only the main A026/A028 histories through35ps production. The latter removes600 retained frames per history (5.05…35.00ps), preserving all1,300 subsequent frames (35.05…100ps). Every unrelated observation remains.

Each case rebuilds the entire cross-bias matrix for its retained data and positive-count state rows, with full state IDs retained. No zero-count state is presented as a disconnected overlap row. The original robust MBAR function, native bias evaluator, hard projection, historical fixed BGP, bins and reference cells are source-pinned. The full-pool baseline must reproduce before any new fit. No case is chosen as best or substituted for the frozen primary.

Outputs include all overlap matrices, connectedness, f_k, globally refitted logweights, exact original indices/state rows, counts, native-reference hard/BGP profiles, fixed early/mid contrasts, fixed s=.6875 height and the physical q_acyl marginal with common operational E–S mass. This is initialization/transient sensitivity, with no new CI, coordinate fitting, MD or convergence claim. Early one-way q_del changes cannot establish stationary correlation times.

Root should format/lint and run `test_selection.py` with coverage before `prepare_launch.py`; then inspect and run its generated `launch_stressfits.sh`. The generated launcher uses one CPU thread, nice19, exact virtualenv path, immutable hashes and a uniquely named detached tmux session. Three fits run serially. Never rerun into existing case directories or overwrite a pinned attempt.
