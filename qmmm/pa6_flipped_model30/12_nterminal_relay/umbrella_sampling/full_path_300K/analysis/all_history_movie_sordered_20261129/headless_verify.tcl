if {[catch {source {/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/all_history_movie_sordered_20261129/headless_bundle/view_path.vmd}} problem]} {puts stderr "SORDER_SCENE_FAILED: $problem";exit 1}
if {[molinfo top get numframes] !=2704 || [molinfo top get numatoms] !=19967} {error {Sordered scene dimensions differ}}
puts SORDER_SCENE_OK
quit
