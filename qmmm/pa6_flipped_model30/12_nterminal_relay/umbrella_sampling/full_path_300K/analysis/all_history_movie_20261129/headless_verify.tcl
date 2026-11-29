if {[catch {source {/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/all_history_movie_20261129/headless_bundle_attempt02/view_path.vmd}} problem]} {puts stderr "ALL_HISTORY_SCENE_FAILED: $problem"; exit 1}
if {[molinfo top get numframes] != 2704 || [molinfo top get numatoms] != 19967} {error {Scene dimensions differ}}
puts ALL_HISTORY_SCENE_OK
quit
