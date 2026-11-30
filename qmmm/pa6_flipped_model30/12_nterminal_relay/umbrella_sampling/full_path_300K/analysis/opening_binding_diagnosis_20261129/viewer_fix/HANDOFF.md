# Corrected pooled-US viewer

Published current/latest_verified to verified_relay_trueBGP_bound_initial_20261129.
All 2752 physical frames/19967 atoms retained; true frozen BGP ordering has zero decreases.
Default frame29 is explicitly illustrative bound ES pool row130299; view_all_samples.vmd starts0.
Native CV max delta: 1.5543122344752192e-15 A. Strict complete Tcl fixtures and actual uncapped pull/checksums passed.
Native VMD unavailable; graphical quality and code coverage unmeasured.

Source helpers are exact attempt04 copies. source_provenance.json records imported local module hashes and the lack of a separately vendored historical dependency closure.
approved_release.json contains all release-specific scope/counts/geometry/narrative and input hashes. Explicit config digest is required; CLI never promotes pointers.

Replay CLI: correct_viewer.py --release-config approved_release.json --approved-config-sha256 3467a189a82f6600a484b34f31edf302bb3096ddce561ed11dbd3f60323e9453 --source-bundle <config source_bundle> --true-frame-cache <config true_frame_cache> --candidate-metrics <config candidate_metrics> --candidate-row 130299 --expected-initial-frame 29 --output-directory NEW_ABSOLUTE_PATH.

Known replay evidence-path limitation: evidence logs/standalone_pull_check currently use the script directory. A repeated preparation explicitly fails if that transfer directory already exists. Preserve this completed evidence and use an isolated source/evidence directory for replay until this is parameterized. This limitation cannot silently publish or replace current because this CLI does not promote.

Final manifest b41bd0bd56fe390e22055d89bb1e505ecef83028c5681c811e7328761d6dac3b; checksum file e970f878f114664a4771f9b1d07b136dcb1f9c4bc804108bca93cca1e4c602b3.
Rollback aliases only to verified_relay_main100_supplement30_controls10_20261129_evening; preserve both bundles.
