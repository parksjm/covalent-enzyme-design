#!/usr/bin/env bash
# Run on the laptop. Download the curated inspection and VMD packages.
set -euo pipefail

usage() {
    echo "Usage: $0 [--designs-only] [--dry-run] [USER@HOST [DESTINATION]]"
    echo "By default, pull from $(id -un)@violet into ./nyl12-inspection-20261021"
}

designs_only=0
if [[ ${1:-} == --designs-only ]]; then
    designs_only=1
    shift
fi

dry_run=0
if [[ ${1:-} == --dry-run ]]; then
    dry_run=1
    shift
fi

if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    usage
    exit 0
fi
if [[ $# -gt 2 ]]; then
    usage >&2
    exit 2
fi
remote=${1:-$(id -un)@violet}
destination=${2:-./nyl12-inspection-20261021}
# Keep the SSH/rsync remote specification unambiguous; SSH aliases are supported.
if [[ ! $remote =~ ^[a-zA-Z0-9_][a-zA-Z0-9_.@-]*$ ]]; then
    echo "Use an SSH alias or USER@HOST (no spaces, colons, or options)." >&2
    exit 2
fi
if [[ -z $destination || $destination == -* ]]; then
    echo "Destination must be a directory path, not an option." >&2
    exit 2
fi
command -v rsync >/dev/null
command -v ssh >/dev/null
if command -v shasum >/dev/null; then
    checksum=(shasum -a 256 -c)
elif command -v sha256sum >/dev/null; then
    checksum=(sha256sum -c)
else
    echo "Install a SHA-256 checksum utility before downloading." >&2
    exit 2
fi

verify_nested_manifests() {
    local root=$1
    local manifest
    local found=0
    while IFS= read -r -d '' manifest; do
        found=1
        (cd "$(dirname "$manifest")" && "${checksum[@]}" "$(basename "$manifest")")
    done < <(find "$root" -name MANIFEST.sha256 -type f -print0)
    if [[ $found -ne 1 ]]; then
        echo "No checksum manifests found under $root" >&2
        return 1
    fi
}

# Verify before migrating the one known obsolete laptop-only wrapper.
verify_current_relay_movie() {
    local root=$1
    local wrapper="$root/view_all_samples.vmd"
    local obsolete_sha=ccfc789ac6002e3db33fec1362dbd61e13ab4827093fafc82cb4fbac4d18cfb9
    local retired="$(dirname "$root")/retired_viewers"
    local archive="$retired/view_all_samples_obsolete_complete_ensemble.vmd.retired"
    (cd "$root" && "${checksum[@]}" SHA256SUMS.txt) || return 1
    if awk '$2 == "view_all_samples.vmd" || $2 == "./view_all_samples.vmd" ||
            $2 == "*view_all_samples.vmd" || $2 == "*./view_all_samples.vmd" {
                found=1
            } END {exit !found}' "$root/SHA256SUMS.txt"; then
        return 0
    fi
    if [[ ! -e $wrapper && ! -L $wrapper ]]; then return 0; fi
    if [[ -L $wrapper || ! -f $wrapper ]] || ! (
        cd "$root" && printf '%s  view_all_samples.vmd\n' "$obsolete_sha" |
            "${checksum[@]}" >/dev/null 2>&1
    ); then
        echo "Warning: preserving unknown/custom viewer: $wrapper" >&2
        return 0
    fi
    if [[ -L $retired || -e $archive || -L $archive ]]; then
        echo "Warning: preserving obsolete viewer; retirement path occupied: $archive" >&2
        return 0
    fi
    mkdir -p "$retired"
    mv -n "$wrapper" "$archive"
    if [[ -e $wrapper ]]; then
        echo "Warning: preserving obsolete viewer; retirement collision: $archive" >&2
    else
        echo "Retired obsolete complete-ensemble viewer: $archive"
    fi
}

pull_current_designs() {
    local stable=/data/jpc/covalent-enzyme-design/analysis/nyl12_design_inspection/current
    local pinned
    pinned=$(ssh "$remote" readlink -f "$stable")
    if [[ $pinned != /data/jpc/covalent-enzyme-design/analysis/nyl12_design_inspection/snapshots/* ]]; then
        echo "Unexpected inspection snapshot path: $pinned" >&2
        return 1
    fi
    local target="$destination/analysis/nyl12_design_inspection/current"
    local files
    files=$(ssh "$remote" cat "$pinned/TRANSFER_FILES.txt")
    local args=(-rtpvz --safe-links)
    if [[ $dry_run -eq 1 ]]; then args+=(--dry-run); else mkdir -p "$target"; fi
    # Manifest-only, deliberately uncapped: includes all_amide_registers.csv,
    # full/site tables and complete model PDBs without a size cutoff.
    rsync "${args[@]}" --files-from=<(printf '%s\n' "$files") "$remote:$pinned/" "$target/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$target" && "${checksum[@]}" MANIFEST.sha256)
        echo "Canonical design inspection: $target/model_metrics.csv"
    fi
}
pull_tier_a_review() {
    local source=/data/jpc/covalent-enzyme-design/analysis/tier_a_review_20261201
    local target="$destination/analysis/tier_a_review_20261201"
    local files
    files=$(ssh "$remote" cat "$source/TRANSFER_FILES.txt")
    local args=(-rtpvz --safe-links)
    if [[ $dry_run -eq 1 ]]; then args+=(--dry-run); else mkdir -p "$target"; fi
    rsync "${args[@]}" --files-from=<(printf '%s\n' "$files") "$remote:$source/" "$target/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$target" && "${checksum[@]}" MANIFEST.sha256)
        echo "Three/four-site Tier A comparison: $target/report.md"
    fi
}

pull_paired_design_ranking() {
    local root=/data/jpc/covalent-enzyme-design/analysis/paired_design_ranking_20261202/follower_release01
    local pinned
    pinned=$(ssh "$remote" readlink -f "$root/current")
    if [[ $pinned != "$root"/cycles/checkpoint_* ]]; then
        echo "Unexpected paired-ranking snapshot path: $pinned" >&2
        return 1
    fi
    local target="$destination/analysis/paired_design_ranking_20261202/current"
    local files
    files=$(ssh "$remote" cat "$pinned/TRANSFER_FILES.txt")
    local args=(-rtpvz --safe-links)
    if [[ $dry_run -eq 1 ]]; then args+=(--dry-run); else mkdir -p "$target"; fi
    rsync "${args[@]}" \
        --files-from=<(printf '%s\nMANIFEST.sha256\nTRANSFER_FILES.txt\n' "$files") \
        "$remote:$pinned/" "$target/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$target" && "${checksum[@]}" MANIFEST.sha256)
        echo "Current paired-seed ranking: $target/report.md"
    fi
}

pull_design_review() {
    local package=$1
    local source=/data/jpc/covalent-enzyme-design/analysis/design_review_20261203/$package
    local target="$destination/analysis/design_review_20261203/$package"
    local files
    files=$(ssh "$remote" cat "$source/TRANSFER_FILES.txt")
    local args=(-rtpvz --safe-links)
    if [[ $dry_run -eq 1 ]]; then args+=(--dry-run); else mkdir -p "$target"; fi
    rsync "${args[@]}" --files-from=<(printf '%s\n' "$files") "$remote:$source/" "$target/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$target" && "${checksum[@]}" MANIFEST.sha256)
        if [[ $package == pymol ]]; then
            echo "All AAAA plus WT PyMOL: $target/load_all.pml"
        else
            echo "WT and design metrics: $target/model_metrics.csv"
        fi
    fi
}

if [[ $designs_only -eq 1 ]]; then
    pull_current_designs
    pull_tier_a_review
    pull_paired_design_ranking
    pull_design_review pymol
    pull_design_review tables
    exit 0
fi

source_dir=/data/jpc/covalent-enzyme-design/output_laptop_inspection_20261021
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$destination"
fi
# No --delete: files already on the laptop are never deleted.
# These exclusions are defensive; the workstation package is already curated.
rsync_args=(-rtpvz --safe-links --max-size=10m)
if [[ $dry_run -eq 1 ]]; then
    rsync_args+=(--dry-run)
fi
rsync "${rsync_args[@]}" \
    --exclude='*.chk' --exclude='*.fchk' --exclude='*.log' \
    --exclude='*.prmtop' --exclude='*.inpcrd' --exclude='*.rst7' \
    --exclude='*.nc' --exclude='*.dcd' --exclude='scratch/' \
    "$remote:$source_dir/" "$destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$destination" && "${checksum[@]}" MANIFEST.sha256)
fi

# This separately curated package contains only selected VMD inspection frames.
# Its DCD files are intentional; exclusions above apply to the older package.
vmd_source=/data/jpc/covalent-enzyme-design/output_vmd_inspection_20261024
vmd_destination="$destination/vmd_initial_final"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$vmd_destination"
fi
vmd_rsync_args=(-rtpvz --safe-links --max-size=100m)
if [[ $dry_run -eq 1 ]]; then
    vmd_rsync_args+=(--dry-run)
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.gz' --include='*.dcd' --include='*.vmd' \
    --include='*.tcl' --include='*.json' --include='*.md' \
    --include='*.png' --include='*.csv' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$vmd_source/" "$vmd_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$vmd_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Download verified. Read $vmd_destination/README.md for VMD instructions."
fi

# Retrospective control calibration: small tables, plots and reproducible sources.
calibration_source=/data/jpc/covalent-enzyme-design/analysis/nyl12_filter_calibration
calibration_destination="$destination/analysis/nyl12_filter_calibration"
if ssh "$remote" test -f "$calibration_source/report.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$calibration_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/__pycache__/***' --exclude='**/.pytest_cache/***' \
        --exclude='/plots/initial_annotations/***' \
        --include='*/' --include='*.json' --include='*.csv' --include='*.md' \
        --include='*.png' --include='*.svg' --include='*.py' --include='*.sh' \
        --include='*.xlsx' --include='*.txt' \
        --include='*.toml' --include='*.lock' --include='*.log' --exclude='*' \
        "$remote:$calibration_source/" "$calibration_destination/"
    if [[ $dry_run -eq 0 ]]; then
        echo "WT/mutant calibration: $calibration_destination/README.md"
        echo "Calibration plots: $calibration_destination/plots/"
    fi
fi

# Exploratory sequence-design pilot: preserve the workstation directory layout.
pilot_source=/data/jpc/covalent-enzyme-design/design/nyl12_ligandmpnn_pilot
pilot_destination="$destination/design/nyl12_ligandmpnn_pilot"
if ssh "$remote" test -f "$pilot_source/accepted_parent/preparation_manifest.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$pilot_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/__pycache__/***' --exclude='*.pt' \
        --exclude='**/clutter/***' \
        --exclude='/backbone_audit/***' --exclude='/prepared/***' \
        --exclude='/preparation_job/***' --exclude='/inputs/relaxed_pdb/***' \
        --exclude='/ensemble_mask_comparison/md_followup/analysis/structural_followup_20261124/coordinate_evidence/***' \
        --exclude='/native_preflight/canonical_pool/***' \
        --exclude='/boltz_validation/source_snapshot/boltz/***' \
        --exclude='/boltz_validation/predictions/runs/***' \
        --exclude='/boltz_validation/predictions/WT/seed_01/***' \
        --exclude='/boltz_validation/checks/***' \
        --exclude='/boltz_validation/models/*/seed_*/relaxation/system/***' \
        --exclude='/boltz_validation/models/*/seed_*/relaxation/inputs/***' \
        --exclude='/boltz_validation/models/*/seed_*/relaxation/minimization/***' \
        --exclude='/boltz_validation/models/*/seed_*/preparation_history/***' \
        --include='*/' --include='*.json' --include='*.csv' --include='*.md' \
        --include='*.fasta' --include='*.fa' --include='*.pdb' --include='*.cif' \
        --include='*.pml' \
        --include='*.py' --include='*.sh' --include='*.log' \
        --include='*.yaml' --include='*.txt' --include='*.jsonl' \
        --include='*.mol2' --include='*.lib' --include='*.frcmod' \
        --include='*.png' --exclude='*' \
        "$remote:$pilot_source/" "$pilot_destination/"
    if [[ $dry_run -eq 0 ]]; then
        echo "LigandMPNN pilot: $pilot_destination/README.md"
    fi
fi

# Native-Thr MD diagnostic: portable overlays, figures and scalar evidence.
thr_diag_source="$pilot_source/ensemble_mask_comparison/md_followup/analysis/native_thr_md_gate_audit_20261124"
thr_diag_destination="$pilot_destination/ensemble_mask_comparison/md_followup/analysis/native_thr_md_gate_audit_20261124"
if ssh "$remote" test -f "$thr_diag_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$thr_diag_destination"; fi
    rsync "${vmd_rsync_args[@]}" --exclude='/coordinate_evidence/***' \
        --include='*/' --include='*.pdb' --include='*.pse' --include='*.png' \
        --include='*.pdf' --include='*.json' --include='*.csv' --include='*.py' \
        --include='*.md' --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$thr_diag_source/" "$thr_diag_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$thr_diag_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Native-Thr overlays: $thr_diag_destination/view_native_thr.py"
    fi
fi

# Current controlling plans, copied directly rather than from an older bundle.
planning_source=/data/jpc/covalent-enzyme-design/docs
planning_destination="$destination/docs"
if [[ $dry_run -eq 0 ]]; then mkdir -p "$planning_destination"; fi
rsync "${rsync_args[@]}" \
    --include='MASTER_PLAN_NYL12_COVALENT_REDESIGN.md' \
    --include='NYL12_THROUGH_NOV30.md' --include='NYL12_UPDATE_20261129.md' \
    --include='BOLTZ_LIGHTNING_QUALIFICATION_20261128.md' \
    --include='NYL12_MECHANISM_ROADMAP.md' \
    --include='VMD_MOVIE_CONVENTIONS.md' \
    --include='PRESENTATION_AND_FIGURE_STYLE.md' \
    --include='MOL_BLENDER_RUNTIME.md' \
    --include='plm_and_filter_calibration_20261121.md' \
    --include='nyl12_ligandmpnn_pilot.md' --include='CURRENT_JOBS.md' \
    --include='standalone_handoff_20261020.md' \
    --include='AMBER_WORKSTATION_RUNTIME.md' \
    --include='ligandmpnn_mask_site_rationale_20261123.md' \
    --exclude='*' "$remote:$planning_source/" "$planning_destination/"

# Current manuscript prose, independent of earlier inspection bundles.
manuscript_source=/data/jpc/covalent-enzyme-design/manuscript
manuscript_destination="$destination/manuscript"
if [[ $dry_run -eq 0 ]]; then mkdir -p "$manuscript_destination"; fi
rsync "${rsync_args[@]}" --include='*/' --include='*.md' --exclude='*' \
    "$remote:$manuscript_source/" "$manuscript_destination/"

# Actual WT pose examples, including a portable PyMOL session and measurements.
pose_source=/data/jpc/covalent-enzyme-design/analysis/wt_pose_orientation_examples_20261123
pose_destination="$destination/analysis/wt_pose_orientation_examples_20261123"
if ssh "$remote" test -f "$pose_source/manifest.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$pose_destination"; fi
    rsync "${vmd_rsync_args[@]}" --include='*/' --include='*.pdb' \
        --include='*.pse' --include='*.png' --include='*.json' --include='*.py' \
        --include='*.md' --exclude='*' "$remote:$pose_source/" "$pose_destination/"
fi

# Current QM/MM work: a small curated tree, organized by stage and window.
qmmm_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_asp272
qmmm_destination="$destination/qmmm/pa6_asp272"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$qmmm_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --exclude='/01_coordinate_drive_to_ti1/live_inspection/' \
    --exclude='/01_coordinate_drive_to_ti1/live_inspection_complete/' \
    --include='*/' --include='*.gz' --include='*.dcd' --include='*.vmd' \
    --include='*.tcl' --include='*.json' --include='*.md' --include='*.png' \
    --include='*.csv' --include='*.py' --include='*.mdin' --include='*.RST' \
    --include='*.cpptraj' --include='*.log' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$qmmm_source/" "$qmmm_destination/"
if [[ $dry_run -eq 0 ]]; then
    verify_nested_manifests "$qmmm_destination"
    echo "QM/MM: $qmmm_destination/plots/distances.png"
    echo "VMD: $qmmm_destination/vmd/view_path.vmd"
    echo "Active E-S optimization: $qmmm_destination/00_es_unrestrained/vmd/view_optimization.vmd"
    echo "Unrestrained TI1 validation: $qmmm_destination/02_ti1_unrestrained_validation/vmd_optimizer_trajectory/view_stage2.vmd"
    echo "Run scripts: $qmmm_destination/scripts/"
fi

# Completed frame-1603 reaction pathways. Each latest immutable bundle contains
# only stripped coordinates and its matching topology.
reaction_paths_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/reaction_paths
reaction_paths_destination="$destination/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/reaction_paths"
for path_name in 01_proton_transfer 02_asynchronous_es_to_ti1; do
    vmd_source="$reaction_paths_source/${path_name}/vmd_progress/latest"
    vmd_destination="$reaction_paths_destination/${path_name}/vmd_progress"
    if [[ $dry_run -eq 0 ]]; then
        mkdir -p "$vmd_destination"
    fi
    rsync "${vmd_rsync_args[@]}" \
        --include='*.parm7' --include='*.dcd' --include='*.vmd' \
        --include='*.json' --include='*.cpptraj' --include='*_export.log' \
        --include='MANIFEST.sha256' \
        --exclude='*' \
        "$remote:$vmd_source/" "$vmd_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$vmd_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Reaction-path VMD: $vmd_destination/reaction_path.vmd"
    fi
done

# Small potential-energy profiles for the direct proton-transfer and
# asynchronous E-S-to-TI1 coordinate drives.
for plot_name in 01_proton_transfer 02_asynchronous_es_to_ti1; do
    if [[ $plot_name == 01_proton_transfer ]]; then
        plot_source="$reaction_paths_source/01_proton_transfer/plots"
    else
        plot_source="$reaction_paths_source/02_asynchronous_es_to_ti1/plots"
    fi
    plot_destination="$reaction_paths_destination/${plot_name}/plots"
    if [[ $dry_run -eq 0 ]]; then
        mkdir -p "$plot_destination"
    fi
    rsync "${vmd_rsync_args[@]}" \
        --include='*.png' --include='*.json' --include='*.csv' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$plot_source/" "$plot_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$plot_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Potential energy: $plot_destination/potential_energy.png"
    fi
done

# Direct proton-transfer umbrella diagnostics and the sequential, downsampled
# production-window movie. Preserve the workstation's campaign-relative layout.
umbrella_campaign_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/04_direct_pt_umbrella_initial
umbrella_campaign_destination="$destination/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/04_direct_pt_umbrella_initial"
overlap_source="$umbrella_campaign_source/analysis/03_production_2ps_overlap"
overlap_destination="$umbrella_campaign_destination/analysis/03_production_2ps_overlap"
mbar_source="$umbrella_campaign_source/analysis/04_mbar_pipeline_smoke_2ps"
mbar_destination="$umbrella_campaign_destination/analysis/04_mbar_pipeline_smoke_2ps"
direct_extension_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/07_direct_pt_umbrella_30ps_violet
direct_extension_destination="$destination/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/07_direct_pt_umbrella_30ps_violet"
mbar_7ps_source="$direct_extension_source/analysis/mbar_7ps_complete/result"
mbar_7ps_destination="$direct_extension_destination/analysis/mbar_7ps_complete/result"
umbrella_vmd_source="$umbrella_campaign_source/visualization/sequential_production_windows"
umbrella_vmd_destination="$umbrella_campaign_destination/visualization/sequential_production_windows"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$overlap_destination" "$mbar_destination" \
        "$mbar_7ps_destination" \
        "$umbrella_vmd_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.json' --include='*.csv' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$overlap_source/" "$overlap_destination/"
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.json' --include='*.csv' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$mbar_source/" "$mbar_destination/"
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.json' --include='*.csv' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$mbar_7ps_source/" "$mbar_7ps_destination/"
umbrella_vmd_rsync_args=(-rtpvz --safe-links --max-size=500m)
if [[ $dry_run -eq 1 ]]; then
    umbrella_vmd_rsync_args+=(--dry-run)
fi
rsync "${umbrella_vmd_rsync_args[@]}" \
    --include='*.parm7' --include='*.dcd' --include='*.vmd' \
    --include='*.json' --include='*.cpptraj' --include='*_export.log' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$umbrella_vmd_source/" "$umbrella_vmd_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$overlap_destination" && "${checksum[@]}" MANIFEST.sha256)
    (cd "$mbar_destination" && "${checksum[@]}" MANIFEST.sha256)
    (cd "$mbar_7ps_destination" && "${checksum[@]}" MANIFEST.sha256)
    (cd "$umbrella_vmd_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Umbrella overlap: $overlap_destination/window_overlap.png"
    echo "Direct MBAR smoke test: $mbar_destination/provisional_pmf.png"
    echo "Direct interim 7-ps MBAR: $mbar_7ps_destination/pmf.png"
    echo "Umbrella VMD: $umbrella_vmd_destination/view_umbrella.vmd"
fi

# Immutable partial-block MBAR pipeline test for the asynchronous campaign.
async_mbar_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/06_asynchronous_umbrella_30ps_azalea/analysis/pipeline_pmf_block01_partial_20261109T2109EST/result
async_mbar_destination="$destination/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/06_asynchronous_umbrella_30ps_azalea/analysis/pipeline_pmf_block01_partial_20261109T2109EST/result"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$async_mbar_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.json' --include='*.csv' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$async_mbar_source/" "$async_mbar_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$async_mbar_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Asynchronous MBAR smoke test: $async_mbar_destination/provisional_pmf.png"
fi

# Window-24 proton-identity and reactive-geometry audit underlying the PMF
# interpretation. Trajectory snapshots remain on violet; only small tables and
# the machine-readable summary are transferred.
proton_audit_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/06_asynchronous_umbrella_30ps_azalea/analysis/window24_proton_state_20261109T2123EST
proton_audit_destination="$destination/qmmm/pa6_resp_gaff2_wt/11_frame1603_12A_reaction_path_20261109/06_asynchronous_umbrella_30ps_azalea/analysis/window24_proton_state_20261109T2123EST"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$proton_audit_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.dat' --include='*.json' --include='MANIFEST.sha256' \
    --exclude='*' \
    "$remote:$proton_audit_source/" "$proton_audit_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$proton_audit_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Window-24 proton audit: $proton_audit_destination/proton_state_summary.json"
fi

# Small static E-S seed screen: canonical Tier A model and catalytic overlays.
static_es_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_static_es_seed
static_es_destination="$destination/qmmm/pa6_static_es_seed"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$static_es_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*/' --include='*.pdb' --include='*.json' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$static_es_source/" "$static_es_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$static_es_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Static E-S seed: $static_es_destination/pa6_l4z_l2_nyl12_wt_model_23_canonical.pdb"
    echo "Catalytic overlays: $static_es_destination/model_{23,40}_alignment/catalytic_site_overlay.pdb"
fi

# Small mechanistic literature and proton-donor reach audit; retain layout.
mechanism_evidence_source=/data/jpc/covalent-enzyme-design/analysis/nyl12_mechanism_evidence_20261118
mechanism_evidence_destination="$destination/analysis/nyl12_mechanism_evidence_20261118"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$mechanism_evidence_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.json' --include='*.md' --include='*.py' --include='*.csv' \
    --exclude='*' \
    "$remote:$mechanism_evidence_source/" "$mechanism_evidence_destination/"

# Bounded model-30 Thr activation/attack grid. Transfer protocol and named
# progress products only; full-system restarts and QM scratch stay on violet.
activation_grid_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/07_ash274_comparison/08_activation_attack_grid
activation_grid_destination="$destination/qmmm/pa6_flipped_model30/07_ash274_comparison/08_activation_attack_grid"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$activation_grid_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='/scripts/' --include='/scripts/*.py' \
    --include='/prepare_grid.py' --include='/run_row.py' \
    --include='/reference_checks/' --include='/reference_checks/*.py' \
    --include='/reference_checks/queue*.json' --include='/reference_checks/README.md' \
    --include='/reference_checks/results.json' --include='/reference_checks/selection.json' \
    --include='/reference_checks/gradient_analysis/' \
    --include='/reference_checks/gradient_analysis/acceptance.json' \
    --include='/reference_checks/gradient_analysis/results.json' \
    --include='/reference_checks/gradient_analysis/projections.csv' \
    --include='/reference_checks/gradient_analysis/directional_derivatives.png' \
    --include='/reference_checks/gradient_analysis/analyze.py' \
    --include='/reference_checks/gradient_analysis/plot.py' \
    --include='/reference_checks/gradient_analysis/verify_embedding.py' \
    --include='/reference_checks/gradient_analysis/test_analysis.py' \
    --include='/occupancy_callback_pilot/' \
    --include='/occupancy_callback_pilot/run_pilot.py' \
    --include='/occupancy_callback_pilot/resume_pilot.py' \
    --include='/occupancy_callback_pilot/runtime_support.py' \
    --include='/occupancy_callback_pilot/verify_callback.py' \
    --include='/occupancy_callback_pilot/monitor_progress.py' \
    --include='/occupancy_callback_pilot/export_support.py' \
    --include='/occupancy_callback_pilot/README.md' \
    --include='/occupancy_callback_pilot/release_endpoint.py' \
    --include='/occupancy_callback_pilot/monitor_release.py' \
    --include='/occupancy_callback_pilot/endpoint_audit/' \
    --include='/occupancy_callback_pilot/endpoint_audit/*.py' \
    --include='/occupancy_callback_pilot/endpoint_audit/*.json' \
    --include='/occupancy_callback_pilot/endpoint_audit/*.csv' \
    --include='/occupancy_callback_pilot/d_reference/' \
    --include='/occupancy_callback_pilot/d_reference/*.py' \
    --include='/occupancy_callback_pilot/d_reference/*.json' \
    --include='/occupancy_callback_pilot/d_reference/*.csv' \
    --include='/occupancy_callback_pilot/d_reference/gaussian_direct/' \
    --include='/occupancy_callback_pilot/d_reference/gaussian_direct/process.json' \
    --include='/occupancy_callback_pilot/d_reference/gfn2_xtb/' \
    --include='/occupancy_callback_pilot/d_reference/gfn2_xtb/process.json' \
    --include='/occupancy_callback_pilot/d_reference/gfn2_xtb/qm_link.xyz' \
    --include='/occupancy_callback_pilot/job_D_reference/' \
    --include='/occupancy_callback_pilot/job_D_release/' \
    --include='/occupancy_callback_pilot/job_D_release_progress/' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/*.json' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/accepted_iterations.jsonl' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/evaluate.mdin' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/accepted_iterations.csv' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/accepted_progress.png' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/accepted_progress.svg' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/progress.json' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/snapshot_stability.json' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/snapshot_energies.csv' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/snapshot_coordinates.csv' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/exported_frames.txt' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/exporter_source/' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/exporter_source/*.py' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/exporter_source/*.json' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/path.parm7' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/path.dcd' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/path.csv' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/energy.svg' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/distances.svg' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/angles.svg' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/view_path.vmd' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/manifest.json' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/MANIFEST.sha256' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/export.cpptraj' \
    --include='/occupancy_callback_pilot/pilot/point_D/unbiased_release/progress/vmd/cpptraj.log' \
    --include='/occupancy_callback_pilot/line_search_diagnosis/' \
    --include='/occupancy_callback_pilot/line_search_diagnosis/*.py' \
    --include='/occupancy_callback_pilot/line_search_diagnosis/*.json' \
    --include='/occupancy_callback_pilot/line_search_diagnosis/*.csv' \
    --include='/occupancy_callback_pilot/callback_proof/' \
    --include='/occupancy_callback_pilot/callback_proof/protocol.json' \
    --include='/occupancy_callback_pilot/callback_proof/evaluations.jsonl' \
    --include='/occupancy_callback_pilot/callback_proof/scientific_acceptance.json' \
    --include='/occupancy_callback_pilot/callback_proof/library_coverage.json' \
    --include='/occupancy_callback_pilot/callback_proof/verification.json' \
    --include='/occupancy_callback_pilot/job_pilot/' \
    --include='/occupancy_callback_pilot/job_callback_proof/' \
    --include='/occupancy_callback_pilot/job_progress/' \
    --include='/occupancy_callback_pilot/job_pilot_continuation/' \
    --include='/occupancy_callback_pilot/job_progress_continuation/' \
    --include='/occupancy_callback_pilot/job_*/command.json' \
    --include='/occupancy_callback_pilot/job_*/status.json' \
    --include='/occupancy_callback_pilot/job_*/run.sh' \
    --include='/occupancy_callback_pilot/pilot/' \
    --include='/occupancy_callback_pilot/pilot/protocol.json' \
    --include='/occupancy_callback_pilot/pilot/preflight.json' \
    --include='/occupancy_callback_pilot/pilot/completion.json' \
    --include='/occupancy_callback_pilot/pilot/continuation_001/' \
    --include='/occupancy_callback_pilot/pilot/continuation_001/protocol.json' \
    --include='/occupancy_callback_pilot/pilot/history/' \
    --include='/occupancy_callback_pilot/pilot/history/line_search_stop/' \
    --include='/occupancy_callback_pilot/pilot/history/line_search_stop/completion.json' \
    --include='/occupancy_callback_pilot/pilot/point_A/history/' \
    --include='/occupancy_callback_pilot/pilot/point_A/history/line_search_stop/' \
    --include='/occupancy_callback_pilot/pilot/point_A/history/line_search_stop/process.json' \
    --include='/occupancy_callback_pilot/pilot/point_A/history/line_search_stop/scientific_acceptance.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/stage.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/process.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/scientific_acceptance.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/process_failure.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/scientific_failure.json' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/accepted_iterations.jsonl' \
    --include='/occupancy_callback_pilot/pilot/point_[ABCD]/continuation_optimizer_events.jsonl' \
    --include='/occupancy_callback_pilot/pilot/progress/' \
    --include='/occupancy_callback_pilot/pilot/progress/accepted_iterations.csv' \
    --include='/occupancy_callback_pilot/pilot/progress/accepted_progress.png' \
    --include='/occupancy_callback_pilot/pilot/progress/accepted_progress.svg' \
    --include='/occupancy_callback_pilot/pilot/progress/progress.json' \
    --include='/occupancy_callback_pilot/pilot/progress/snapshot_stability.json' \
    --include='/occupancy_callback_pilot/pilot/progress/snapshot_energies.csv' \
    --include='/occupancy_callback_pilot/pilot/progress/snapshot_coordinates.csv' \
    --include='/occupancy_callback_pilot/pilot/progress/exported_frames.txt' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/manifest.json' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/monitor_progress.py' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/export_support.py' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/export_water_path.py' \
    --include='/occupancy_callback_pilot/pilot/progress/exporter_source/water_path_vmd_support.py' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/path.parm7' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/path.dcd' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/path.csv' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/energy.svg' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/distances.svg' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/angles.svg' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/view_path.vmd' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/manifest.json' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/MANIFEST.sha256' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/export.cpptraj' \
    --include='/occupancy_callback_pilot/pilot/progress/vmd/cpptraj.log' \
    --include='/proton_occupancy_audit/' \
    --include='/proton_occupancy_audit/*.json' --include='/proton_occupancy_audit/*.csv' \
    --include='/proton_occupancy_audit/*.png' --include='/proton_occupancy_audit/*.py' \
    --include='/occupancy_coordinate_preflight/' \
    --include='/occupancy_coordinate_preflight/coordinate_definition.json' \
    --include='/occupancy_coordinate_preflight/analytic_implementation.json' \
    --include='/occupancy_coordinate_preflight/attempt_2/' \
    --include='/occupancy_coordinate_preflight/attempt_2/scientific_acceptance_corrected.json' \
    --include='/diagnostic_activation_release/' \
    --include='/diagnostic_activation_release/*.json' \
    --include='/diagnostic_activation_release/*.py' \
    --include='/diagnostic_activation_release/unrestrained.mdin' \
    --include='/diagnostic_activation_release/vmd/' \
    --include='/diagnostic_activation_release/vmd/*' \
    --include='/release_queue_status.json' --include='/queue_candidate_releases.py' \
    --include='/release_queue_support.py' --include='/release_execution.py' \
    --include='/protocol.json' --include='/grid_points.json' \
    --include='/grid_targets.csv' --include='/progress/' \
    --include='/progress/**/' --include='/progress/**/grid_heatmap.png' \
    --include='/progress/**/grid_points.csv' \
    --include='/progress/**/view_path.vmd' \
    --include='/progress/**/path.parm7' --include='/progress/**/path.dcd' \
    --include='/progress/**/energy.svg' --include='/progress/**/distances.svg' \
    --include='/progress/**/angles.svg' --include='/progress/**/path.csv' \
    --include='/progress/**/export.cpptraj' --include='/progress/**/cpptraj.log' \
    --include='/progress/**/manifest.json' \
    --include='/progress/**/MANIFEST.sha256' --exclude='*' \
    "$remote:$activation_grid_source/" "$activation_grid_destination/"
if [[ $dry_run -eq 0 ]]; then
    echo "Activation/attack grid protocol: $activation_grid_destination/protocol.json"
    echo "Activation/attack grid progress: $activation_grid_destination/progress/"
fi

# Relay acylation campaign: compact reports and latest accepted-state movie only.
relay_campaign_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/07_ash274_comparison/09_water_relay_acylation
relay_campaign_destination="$destination/qmmm/pa6_flipped_model30/07_ash274_comparison/09_water_relay_acylation"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$relay_campaign_destination"
fi
rsync "${vmd_rsync_args[@]}" --copy-links \
    --exclude='*.ncrst' --exclude='*.rst7' --exclude='*.nc' \
    --exclude='evaluations/' --exclude='frame_links/' --exclude='.building_*/' \
    --exclude='accepted_iterations.jsonl' --exclude='accepted_iterations.json' \
    --exclude='native_evidence.jsonl' --exclude='preparation_history/' \
    --exclude='construction_diagnostic*' \
    --exclude='*.so' --exclude='*.o' --exclude='*.exe' \
    --exclude='/progress/update_*/' \
    --exclude='/04_neb/progress/update_*/' \
    --exclude='/04_neb/progress/source_milestones/' \
    --exclude='/04_neb/history/' \
    --exclude='/04_neb/spacing_tests/**/progress/update_*/' \
    --exclude='/04_neb/spacing_tests/**/source_milestones/' \
    --exclude='/04_neb/spacing_tests/**/source_snapshot*/' \
    --exclude='/04_neb/spacing_tests/**/inputs/' \
    --exclude='/04_neb/spacing_tests/**/history/' \
    --include='/04_neb/spacing_tests/**/calculation/' \
    --include='/04_neb/spacing_tests/**/calculation/minimize.mdin' \
    --exclude='/04_neb/spacing_tests/**/calculation/***' \
    --include='/04_neb/calculation/' \
    --include='/04_neb/calculation/minimize.mdin' \
    --exclude='/04_neb/calculation/***' --exclude='*.xyz' --exclude='*.xyz.gz' \
    --exclude='*.mdout' --exclude='native_report.mdout' \
    --include='/04_neb/spacing_tests/**/progress/' \
    --include='/04_neb/spacing_tests/**/progress/latest/' \
    --include='/04_neb/spacing_tests/**/progress/latest/***' \
    --include='/04_neb/progress/' --include='/04_neb/progress/latest/' \
    --include='/04_neb/progress/latest/***' \
    --include='/04_neb/progress/progress.json' \
    --include='/04_neb/progress/monitor_status.json' \
    --include='/progress/' --include='/progress/latest/' \
    --include='/progress/latest/***' --include='/progress/progress.json' \
    --include='/progress/snapshot_stability.json' \
    --include='*/' --include='*.json' --include='*.jsonl' \
    --include='*.csv' --include='*.md' --include='*.py' --include='*.sh' \
    --include='*.mdin' --include='*.png' --include='*.svg' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$relay_campaign_source/" "$relay_campaign_destination/"
if [[ $dry_run -eq 0 ]]; then
    echo "Relay campaign accepted progress: $relay_campaign_destination/progress/latest/"
fi

# Final embedded-method comparison and DFT-corrected periodic-path diagnostic.
method_benchmark_source=/data/jpc/covalent-enzyme-design/qmmm/benchmarks/03_direct_pt_embedded_method_comparison/final_analysis
method_benchmark_destination="$destination/qmmm/benchmarks/03_direct_pt_embedded_method_comparison/final_analysis"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$method_benchmark_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.json' --include='*.csv' \
    --include='*.md' --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$method_benchmark_source/" "$method_benchmark_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$method_benchmark_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Embedded-method benchmark: $method_benchmark_destination/dft_corrected_periodic_profile.png"
fi

# Download the acylenzyme/NEB artifacts already mirrored on violet.
# Workstation-to-workstation refreshes are separate from laptop downloads.
acyl_source="$reaction_paths_source/03_acylenzyme_neb"
acyl_destination="$reaction_paths_destination/03_acylenzyme_neb"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$acyl_destination" "$destination/docs"
fi
rsync "${vmd_rsync_args[@]}" --exclude='vmd_progress/' --exclude='clutter/' --include='*/' --include='latest' \
    --include='*.json' --include='*.csv' --include='*.svg' --include='*.png' \
    --include='*.dcd' --include='*.parm7' --include='*.vmd' \
    --include='*.cpptraj' --include='*_export.log' --include='MANIFEST.sha256' \
    --include='*.py' --include='*.sh' --include='*.mdin' --include='*.RST' \
    --exclude='*' "$remote:$acyl_source/" "$acyl_destination/"
rsync "${rsync_args[@]}" \
    "$remote:/data/jpc/covalent-enzyme-design/docs/acylenzyme_backward_path_20261110.md" \
    "$destination/docs/"
rsync "${rsync_args[@]}" \
    "$remote:/data/jpc/covalent-enzyme-design/docs/nyl12_active_site_conservation_20261110.md" \
    "$destination/docs/"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$destination/analysis/nyl12_active_site_conservation_20261110"
fi
rsync "${rsync_args[@]}" \
    "$remote:/data/jpc/covalent-enzyme-design/analysis/nyl12_active_site_conservation_20261110/" \
    "$destination/analysis/nyl12_active_site_conservation_20261110/"

# Download only the latest acylenzyme band, not every archived iteration.
if ssh "$remote" test -d "$acyl_source/vmd_progress/latest"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$acyl_destination/vmd_progress/latest"; fi
    rsync "${vmd_rsync_args[@]}" --exclude='source_restarts/' \
        "$remote:$acyl_source/vmd_progress/latest/" "$acyl_destination/vmd_progress/latest/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$acyl_destination/vmd_progress/latest" && "${checksum[@]}" MANIFEST.sha256)
    fi
else
    echo "Acylenzyme NEB VMD band is not available yet."
fi

# Small reproducible flipped-pose screening tables and mechanism assessment.
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$destination/analysis/pa6_binding_orientation_20261110" "$destination/docs"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.csv' --include='*.json' --exclude='*' \
    "$remote:/data/jpc/covalent-enzyme-design/analysis/pa6_binding_orientation_20261110/" \
    "$destination/analysis/pa6_binding_orientation_20261110/"
rsync "${vmd_rsync_args[@]}" \
    "$remote:/data/jpc/covalent-enzyme-design/docs/pa6_flipped_pose_screen_20261110.md" \
    "$remote:/data/jpc/covalent-enzyme-design/docs/nyl12_alternative_proton_routes_20261110.md" \
    "$destination/docs/"

# Intentional stop record for the retained direct-proton-transfer umbrella data.
rsync "${vmd_rsync_args[@]}" \
    "$remote:/data/jpc/covalent-enzyme-design/docs/direct_pt_umbrella_stop_20261110.md" \
    "$destination/docs/"

# N-terminal relay: both branch movies, plots and compact controlling metadata.
nterminal_relay_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay
nterminal_relay_destination="$destination/qmmm/pa6_flipped_model30/12_nterminal_relay"
if ssh "$remote" test -f "$nterminal_relay_source/config.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$nterminal_relay_destination"; fi
    nterminal_relay_rsync_args=(-rtpvz --safe-links --max-size=500m)
    if [[ $dry_run -eq 1 ]]; then nterminal_relay_rsync_args+=(--dry-run); fi
    rsync "${nterminal_relay_rsync_args[@]}" \
        --exclude='**/source_snapshot/***' --exclude='**/clutter/***' \
        --exclude='**/columns/***' --exclude='**/hessian*/***' \
        --exclude='/model/***' --exclude='**/coordinate_drive/***' \
        --exclude='**/native/***' --exclude='**/__pycache__/***' \
        --include='/01_activation_reverse/' --include='/02_acylation_forward/' \
        --include='/connectivity_audit/' --include='/connectivity_audit/*.json' \
        --include='/connectivity_audit/*.md' \
        --include='/plots/' --include='/plots/*.png' \
        --include='/plots/*.json' --include='/plots/*.csv' --include='/plots/*.py' \
        --include='/umbrella_sampling/' \
        --include='/umbrella_sampling/README.md' \
        --include='/umbrella_sampling/full_path_300K/' \
        --include='/umbrella_sampling/full_path_300K/*.json' \
        --include='/umbrella_sampling/full_path_300K/*.sha256' \
        --include='/umbrella_sampling/full_path_300K/README.md' \
        --include='/umbrella_sampling/full_path_300K/plots/' \
        --include='/umbrella_sampling/full_path_300K/plots/*.png' \
        --include='/umbrella_sampling/full_path_300K/plots/*.pdf' \
        --include='/umbrella_sampling/full_path_300K/plots/*.json' \
        --include='/umbrella_sampling/full_path_300K/plots/*.csv' \
        --include='/umbrella_sampling/full_path_300K/plots/*.py' \
        --include='/umbrella_sampling/full_path_300K/relay_us_azalea_20261125/' \
        --include='/umbrella_sampling/full_path_300K/relay_us_azalea_20261125/runtime_summary.json' \
        --include='/umbrella_sampling/full_path_300K/relay_us_azalea_20261125/plan.json' \
        --include='/umbrella_sampling/full_path_300K/relay_us_azalea_20261125/launch_argv.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_readable/' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_readable/*.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_readable/*.pdf' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_readable/acceptance.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_corrected/' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_corrected/relay_progress_ordered_overlap*.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/latest_refresh_*/publication_*_corrected/relay_progress_ordered_overlap*.pdf' \
        --include='/umbrella_sampling/full_path_300K/analysis/fixed_burnin_20261126/' \
        --include='/umbrella_sampling/full_path_300K/analysis/fixed_burnin_20261126/*.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/fixed_burnin_20261126/README.md' \
        --include='/umbrella_sampling/full_path_300K/analysis/pmf_uncertainty_20261126/' \
        --include='/umbrella_sampling/full_path_300K/analysis/pmf_uncertainty_20261126/uncertainty_*.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/pmf_uncertainty_20261126/checkpoint_*.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/pmf_uncertainty_20261126/selection_sensitivity.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/continuous_*ps_analysis.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/continuous_*ps_uncertainty.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/continuous_*ps_publication.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/blockwise_*ps_uncertainty.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/cutoff_audit_20261126/' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/cutoff_audit_20261126/*.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/cutoff_audit_20261126/*.npz' \
        --include='/umbrella_sampling/full_path_300K/analysis/continuous_window_20261126/cutoff_audit_20261126/*.py' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/README.md' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/plan.json' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/prepared.json' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/preparation_provenance.json' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/preflight.json' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/root_review.json' \
        --include='/umbrella_sampling/full_path_300K/continuation_60ps_20261126/gate_status.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_mbar_progression_20261125.md' \
        --include='/umbrella_sampling/full_path_300K/analysis/direct_relay_compatibility_20261125.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/readiness_*.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/readiness_*.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/first_coverage_20261125/' \
        --include='/umbrella_sampling/full_path_300K/analysis/first_coverage_20261125/checkpoint_*/' \
        --include='/umbrella_sampling/full_path_300K/analysis/first_coverage_20261125/checkpoint_*/analysis.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/first_coverage_20261125/checkpoint_*/analysis.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/first_coverage_20261125/checkpoint_*/analysis_request.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/latest_progression.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/latest_checkpoint.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/analysis.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/analysis.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/pmf_05ps_readable.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/progression.png' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/source.json' \
        --include='/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/checkpoint_*ps/analysis_request.json' \
        --include='/umbrella_sampling/full_path_300K/vmd_progress/' \
        --exclude='/umbrella_sampling/full_path_300K/vmd_progress/current/***' \
        --include='/umbrella_sampling/full_path_300K/vmd_progress/relay_us_movie_5ps_20261126/***' \
        --include='/vmd_progress/***' --include='/*/vmd_progress/***' \
        --include='/*/plots/' --include='/*/plots/*.png' \
        --include='/*/plots/*.json' --include='/*/plots/*.csv' \
        --include='/*.json' --include='/README.md' \
        --include='/*/config.json' --include='/*/*plan*.json' \
        --include='/*/*approval*.json' --include='/*/*authorization*.json' \
        --include='/*/*status*.json' --include='/*/progress.json' \
        --include='/*/progress.csv' \
        --include='/00_conditional_queue/' --include='/00_conditional_queue/job/' \
        --include='/00_conditional_queue/job/status.json' \
        --include='/00_conditional_queue/job/command.json' --exclude='*' \
        "$remote:$nterminal_relay_source/" "$nterminal_relay_destination/"
    if [[ $dry_run -eq 0 ]]; then
        if [[ -f "$nterminal_relay_destination/vmd_progress/SHA256SUMS.txt" ]]; then
            (cd "$nterminal_relay_destination/vmd_progress" && "${checksum[@]}" SHA256SUMS.txt)
        fi
        echo "Current canonical relay PMF: $nterminal_relay_destination/umbrella_sampling/full_path_300K/plots/relay_canonical_latest.png"
        echo "Current relay US movie: $nterminal_relay_destination/umbrella_sampling/full_path_300K/vmd_progress/current/view_path.vmd"
        echo "N-terminal relay movies: $nterminal_relay_destination/BRANCH/vmd_progress/view_path.vmd"
        echo "N-terminal relay plots: $nterminal_relay_destination/BRANCH/plots/"
        echo "Cumulative PMF progression (when available): $nterminal_relay_destination/umbrella_sampling/full_path_300K/analysis/cumulative_progression_20261125/latest_progression.png"
        echo "Continuous-window PMF with 95% statistical intervals: $nterminal_relay_destination/umbrella_sampling/full_path_300K/plots/pmf_latest.png"
        echo "Neighbor-pair overlap: $nterminal_relay_destination/umbrella_sampling/full_path_300K/plots/neighbor_overlap_latest.png"
    fi
fi

# Deacylation hydration: transfer the complete curated movie with its topology,
# plus water-analysis tables/figures. Raw full-system MD segments stay on Violet.
hydration_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance
hydration_destination="$destination/qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance"
hydration_rsync_args=(-rtpvz --safe-links --max-size=500m)
if [[ $dry_run -eq 1 ]]; then hydration_rsync_args+=(--dry-run); fi
if ssh "$remote" test -f "$hydration_source/vmd_progress/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$hydration_destination"; fi
    rsync "${hydration_rsync_args[@]}" \
        --exclude='**/clutter/***' --exclude='/analysis/failed_*/***' \
        --exclude='/analysis/*_initial_*.csv' \
        --include='/vmd_progress/***' --include='/analysis/***' \
        --include='/continuation_101ps_plan.json' \
        --include='/continuation_101ps_job/' \
        --include='/continuation_101ps_job/status.json' \
        --include='/continuation_101ps_job/job.log' \
        --include='/replicas/' --include='/replicas/README.md' \
        --include='/replicas/replica_0[23]_*/' \
        --include='/replicas/replica_0[23]_*/vmd_progress/***' \
        --include='/replicas/replica_0[23]_*/analysis/' \
        --include='/replicas/replica_0[23]_*/analysis/report.*' \
        --include='/replicas/replica_0[23]_*/analysis/nearest_water_geometry.png' \
        --include='/replicas/replica_0[23]_*/analysis/nearest_water_per_frame.csv' \
        --include='/replicas/replica_0[23]_*/replica_*.json' \
        --include='/replicas/replica_0[23]_*/README.md' \
        --include='/README.md' --include='/hydration_endpoint_status_20261124.json' \
        --exclude='*' \
        "$remote:$hydration_source/" "$hydration_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$hydration_destination/vmd_progress" && "${checksum[@]}" MANIFEST.sha256)
        echo "Deacylation hydration VMD: $hydration_destination/vmd_progress/view_hydration.vmd"
        echo "Attacking-water analysis: $hydration_destination/analysis/report.json"
        for hydration_replica in "$hydration_destination"/replicas/replica_0[23]_*; do
            if [[ -f "$hydration_replica/vmd_progress/MANIFEST.sha256" ]]; then
                (cd "$hydration_replica/vmd_progress" && "${checksum[@]}" MANIFEST.sha256)
                echo "Hydration replica VMD: $hydration_replica/vmd_progress/view_hydration.vmd"
            fi
        done
    fi
fi

# Flipped model30: compact coordinates, run inputs and the complete latest VMD
# bundle. Materialize latest symlinks; skip immutable historical movie copies.
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$destination/qmmm/pa6_flipped_model30"
    echo "TS search VMD: $destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/06_dimer_ts/vmd_progress/latest/view_ts_optimization.vmd"
    echo "Converged TS VMD: $destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/vmd_progress/latest/view_ts_optimization.vmd"
fi
# Per-column Hessian displacements and receipts are too fine-grained for laptop inspection.
rsync "${vmd_rsync_args[@]}" --copy-links \
    --exclude='/12_nterminal_relay/' \
    --exclude='/13_deacylation_pilot/' \
    --exclude='**/ts_hessian/columns/***' \
    --exclude='**/columns/column_*/***' \
    --exclude='source_snapshot/' --exclude='clutter/' \
    --exclude='nterminal_relay_releases_20261123/' \
    --exclude='/11_leaving_group_relay_screen/coarse/' \
    --exclude='/11_leaving_group_relay_screen/coarse_nonflipped/' \
    --exclude='/11_leaving_group_relay_screen/refined/' \
    --exclude='/11_leaving_group_relay_screen/assisted_refined/' \
    --exclude='/11_leaving_group_relay_screen/pilot/' \
    --exclude='/11_leaving_group_relay_screen/selection_revision_02/' \
    --exclude='/11_leaving_group_relay_screen/source_snapshot_nonflipped/' \
    --exclude='/11_leaving_group_relay_screen/assisted_source_snapshot/' \
    --exclude='/11_leaving_group_relay_screen/assisted_review*/ranked_assisted_candidates.json' \
    --exclude='/10_wt_protonation_md/analysis_after_md/occupancy/*.csv' \
    --exclude='/10_wt_protonation_md/analysis_after_md/relay/new_four/*_paths.csv' \
    --include='/10_wt_protonation_md/analysis_after_md/logs/*.log' \
    --include='/10_wt_protonation_md/analysis_after_md/job/job.log' \
    --include='/10_wt_protonation_md/analysis_after_md/run_analysis.sh' \
    --exclude='/07_ash274_comparison/09_water_relay_acylation/' \
    --exclude='/07_ash274_comparison/07_water_to_asp272_ti1_like/history/' \
    --exclude='vmd_progress/update_*/' --include='*/' \
    --include='endpoint_complex.pdb' --include='raw_model30.pdb' \
    --include='*.json' --include='min.in' --include='measure_endpoint.py' \
    --include='*.mdin' --include='*.RST' --include='run.sh' \
    --include='*.cpptraj' --include='*_export.log' \
    --include='MANIFEST.sha256' \
    --include='*.vmd' --include='*.tcl' --include='*.dcd' \
    --include='stripped.parm7' --include='stripped.parm7.gz' \
    --include='trajectory_export.log' --include='topology_export.log' \
    --include='*.png' --include='*.csv' --include='*.md' \
    --exclude='*' \
    "$remote:/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/" \
    "$destination/qmmm/pa6_flipped_model30/"

# One compact 99-frame endpoint-minimization movie plus its small acceptance
# plot and analysis table. Preserve the workstation campaign-relative layout.
downhill_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K
downhill_destination="$destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K"
downhill_vmd_destination="$downhill_destination/vmd_progress/latest"
downhill_plots_destination="$downhill_destination/plots"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$downhill_vmd_destination" "$downhill_plots_destination"
fi
rsync "${vmd_rsync_args[@]}" --copy-links \
    --include='stripped.parm7' --include='trajectory.dcd' \
    --include='view_downhill_minimizations.vmd' --include='README.md' \
    --include='frame_manifest.json' --include='reactive_distances.csv' \
    --include='trajectory_export.log' --include='export_downhill_minimization_vmd.py' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$downhill_source/vmd_progress/latest/" "$downhill_vmd_destination/"
rsync "${vmd_rsync_args[@]}" \
    --include='endpoint_minimization_progress.png' \
    --include='endpoint_minimization_analysis.json' --exclude='*' \
    "$remote:$downhill_source/plots/" "$downhill_plots_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$downhill_vmd_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Endpoint minimization VMD: $downhill_vmd_destination/view_downhill_minimizations.vmd"
    echo "Endpoint minimization analysis: $downhill_plots_destination/endpoint_minimization_analysis.json"
    echo "Endpoint minimization plot: $downhill_plots_destination/endpoint_minimization_progress.png"
fi

# Current in-progress regular NEB band: a stable native history-matched frame.
# Keep its full-system source restarts so the nested export checksum verifies.
saved_neb_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/vmd_progress/saved_history_frame_000104
saved_neb_destination="$destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/vmd_progress/saved_history_frame_000104"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$saved_neb_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='source_restarts/' --include='source_restarts/*.ncrst' \
    --include='*.parm7' --include='*.dcd' --include='*.vmd' \
    --include='*.json' --include='*.cpptraj' --include='*_export.log' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$saved_neb_source/" "$saved_neb_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$saved_neb_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Current native NEB VMD (saved-history frame; cycle unverified): $saved_neb_destination/reaction_path.vmd"
fi

# Latest complete report from native NEB mdout. This energy-only profile is
# provisional and intentionally has no saved-coordinate-frame association.
neb_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/plots
neb_destination="$destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/plots"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$neb_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.py' --include='*.png' --include='*.svg' \
    --include='*.json' --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$neb_source/" "$neb_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$neb_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Latest provisional NEB energy profile: $neb_destination/latest_neb_energy_profile.png"
fi

ash_si_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/06_ash272_comparison/04_md_validation_20261113/results_attempt1/si_matched_panels
ash_si_destination="$destination/qmmm/pa6_flipped_model30/06_ash272_comparison/04_md_validation_20261113/results_attempt1/si_matched_panels"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$ash_si_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.png' --include='*.pdf' --exclude='*' \
    "$remote:$ash_si_source/" "$ash_si_destination/"

for ash_case in replica_1_tier_A replica_1_tier_B replica_2_tier_A replica_2_tier_B; do
    ash_vmd_source="/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/06_ash272_comparison/06_qmmm_optimizations/$ash_case/vmd_optimization"
    ash_vmd_destination="$destination/qmmm/pa6_flipped_model30/06_ash272_comparison/06_qmmm_optimizations/$ash_case/vmd_optimization"
    if [[ $dry_run -eq 0 ]]; then
        mkdir -p "$ash_vmd_destination"
    fi
    rsync "${vmd_rsync_args[@]}" \
        --include='*.dcd' --include='*.parm7' --include='*.vmd' \
        --include='*.cpptraj' --include='*.json' --include='*.log' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$ash_vmd_source/" "$ash_vmd_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$ash_vmd_destination" && "${checksum[@]}" MANIFEST.sha256)
    fi
done

# Completed, converged 24-image trace-seeded direct-route NEB movie and audits.
trace_neb_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/vmd_final_24img/final_24img
trace_neb_destination="$destination/qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/vmd_final_24img/final_24img"
if [[ $dry_run -eq 0 ]]; then
    mkdir -p "$trace_neb_destination"
fi
rsync "${vmd_rsync_args[@]}" \
    --include='*.parm7' --include='*.dcd' --include='*.vmd' \
    --include='*.json' --include='*.csv' --include='*.cpptraj' \
    --include='*.log' --include='*.md' --include='*.png' \
    --include='MANIFEST.sha256' --exclude='*' \
    "$remote:$trace_neb_source/" "$trace_neb_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$trace_neb_destination" && "${checksum[@]}" MANIFEST.sha256)
    echo "Completed 24-image NEB VMD: $trace_neb_destination/reaction_path.vmd"
    echo "NEB profile: $trace_neb_destination/energy_profile.png"
    echo "Reactive distances: $trace_neb_destination/reactive_distances.csv"
fi

# NEB-seeded two-coordinate US: compact current diagnostics and window views.
trace_us_source="${trace_neb_source%/vmd_final_24img/final_24img}/umbrella_sampling"
trace_us_destination="${trace_neb_destination%/vmd_final_24img/final_24img}/umbrella_sampling"
if ssh "$remote" test -f "$trace_us_source/prepared.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$trace_us_destination"; fi
    # This validated movie trajectory is 433 MiB; the generic VMD pull cap is 100 MiB.
    trace_us_rsync_args=(-rtpvz --safe-links --max-size=500m)
    if [[ $dry_run -eq 1 ]]; then trace_us_rsync_args+=(--dry-run); fi
    rsync "${trace_us_rsync_args[@]}" --copy-links \
        --exclude='/nterminal_relay_releases_20261123/***' \
        --exclude='/inputs/' \
        --exclude='/analysis_job/' --exclude='/preparation_history/' \
        --exclude='/vmd_dynamic/work/***' \
        --include='/vmd_dynamic/' --include='/vmd_dynamic/***' \
        --exclude='/native_boundary_probe*/' \
        --exclude='/execution_preflight/' --exclude='**/preparation_history/***' \
        --exclude='**/__pycache__/***' \
        --include='**/*source_snapshot/' --include='**/*source_snapshot/**/' \
        --include='**/*source_snapshot/**/*.py' \
        --include='**/*source_snapshot/source_sha256.json' \
        --exclude='**/*source_snapshot/***' \
        --exclude='**/incoming/***' --exclude='**/job/***' --exclude='**/sync_job/***' \
        --include='/analysis/' --include='/analysis/latest/' \
        --include='/analysis/latest/***' \
        --include='/analysis/pmf_latest/' --include='/analysis/pmf_latest/***' \
        --include='/analysis/fixed_burnin_20261126/' \
        --include='/analysis/fixed_burnin_20261126/direct_*ps_analysis.json' \
        --include='/analysis/fixed_burnin_20261126/direct_*ps_publication.json' \
        --include='/analysis/fixed_burnin_20261126/direct_fixed_pmf_watch_status.json' \
        --include='/analysis/fixed_burnin_20261126/physical_model_audit.json' \
        --include='/analysis/fixed_burnin_20261126/comparison_summary.json' \
        --include='/analysis/fixed_burnin_20261126/README.md' \
        --exclude='/analysis/fixed_burnin_20261126/***' \
        --exclude='/analysis/*/' \
        --include='/continuation_60ps_20261126/' \
        --include='/continuation_60ps_20261126/plan.json' \
        --include='/continuation_60ps_20261126/root_review.json' \
        --include='/continuation_60ps_20261126/README.md' \
        --exclude='/continuation_60ps_20261126/***' \
        --include='/plots/' --include='/plots/*.png' --include='/plots/*.pdf' \
        --include='/plots/*_source.json' --exclude='/plots/***' \
        --include='/window_*/progress/***' \
        --include='*/' --include='*.json' --include='*.csv' \
        --include='*.md' --include='*.mdin' --include='*.RST' \
        --include='*.png' --include='*.svg' --include='*.log' \
        --exclude='*' \
        "$remote:$trace_us_source/" "$trace_us_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$trace_us_destination/vmd_dynamic" && "${checksum[@]}" MANIFEST.sha256)
        echo "NEB-seeded US diagnostics: $trace_us_destination/analysis/latest/"
        echo "Historical marginal q_acyl PMF: $trace_us_destination/analysis/pmf_latest/"
        echo "Matched fixed-discard PMFs and comparison: $trace_us_destination/plots/"
        echo "NEB-seeded US dynamic movie: $trace_us_destination/vmd_dynamic/view_umbrella.vmd"
    fi
fi

# Cumulative accepted frames of the ASH274 water-relay TI1-like diagnostic.
water_path_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/07_ash274_comparison/07_water_to_asp272_ti1_like/vmd_progress
water_path_destination="$destination/qmmm/pa6_flipped_model30/07_ash274_comparison/07_water_to_asp272_ti1_like/vmd_progress"
if ssh "$remote" test -f "$water_path_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$water_path_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --include='*.parm7' --include='*.dcd' --include='*.vmd' \
        --include='*.json' --include='*.csv' --include='*.svg' \
        --include='*.cpptraj' --include='*.log' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$water_path_source/" "$water_path_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$water_path_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Water-relay VMD: $water_path_destination/view_path.vmd"
        echo "Water-relay energy: $water_path_destination/energy.svg"
    fi
fi

# Progress briefing: editable deck, PDF, source JSON and figure provenance.
briefing_source=/data/jpc/covalent-enzyme-design/docs/presentations/nyl12_progress_20261123
briefing_destination="$destination/docs/presentations/nyl12_progress_20261123"
if ssh "$remote" test -f "$briefing_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$briefing_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='/source_history_before_mask_update/***' \
        --exclude='/assets/mol_blender/***' \
        --include='*/' \
        --include='*.pptx' --include='*.pdf' --include='*.png' \
        --include='*.json' --include='*.md' --include='*.sh' \
        --include='*.svg' --include='*.py' --include='*.pse' --include='*.txt' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$briefing_source/" "$briefing_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$briefing_destination" && "${checksum[@]}" MANIFEST.sha256)
        briefing_name=$(awk '$2 ~ /^Nyl12_PA6_progress_[0-9]+[.]pptx$/ {print $2}' \
            "$briefing_destination/MANIFEST.sha256")
        if [[ -z "$briefing_name" || "$briefing_name" == *$'\n'* || ! -f "$briefing_destination/$briefing_name" ]]; then
            echo "Expected one current dated PowerPoint in the briefing manifest." >&2
            exit 1
        fi
        echo "Nyl12 progress deck: $briefing_destination/$briefing_name"
    fi
fi

# Frozen native-Thr calibration: compact results and reproducible analysis.
native_gate_source=/data/jpc/covalent-enzyme-design/analysis/native_thr_gate_calibration_20261123
native_gate_destination="$destination/analysis/native_thr_gate_calibration_20261123"
if ssh "$remote" test -f "$native_gate_source/results/calibration.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$native_gate_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/__pycache__/***' --include='*/' \
        --include='*.json' --include='*.csv' --include='*.png' \
        --include='*.md' --include='*.py' --include='*.sh' --exclude='*' \
        "$remote:$native_gate_source/" "$native_gate_destination/"
fi

# Unbiased N-terminal relay releases: verified progress movies, not raw QM data.
relay_release_source="$trace_us_source/nterminal_relay_releases_20261123"
relay_release_destination="$trace_us_destination/nterminal_relay_releases_20261123"
if ssh "$remote" test -f "$relay_release_source/prepared.json"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$relay_release_destination"; fi
    relay_release_rsync_args=(-rtpvz --safe-links --max-size=500m)
    if [[ $dry_run -eq 1 ]]; then relay_release_rsync_args+=(--dry-run); fi
    rsync "${relay_release_rsync_args[@]}" \
        --rsync-path="flock --shared -- $relay_release_source/.vmd_export.lock rsync" \
        --exclude='/clutter/***' \
        --exclude='**/columns/***' \
        --include='/*/vmd_progress_verified/***' \
        --exclude='**/work/***' --exclude='**/__pycache__/***' \
        --exclude='**/source_snapshot/***' --exclude='/parameters_3ob/***' \
        --exclude='**/inputs/***' --exclude='**/vmd_initial_progress/***' \
        --include='*/' --include='*.json' --include='*.csv' \
        --include='*.md' --include='*.png' --include='*.py' --include='*.sh' \
        --exclude='*' \
        "$remote:$relay_release_source/" "$relay_release_destination/"
    if [[ $dry_run -eq 0 ]]; then
        verify_nested_manifests "$relay_release_destination"
        echo "Relay release movies: $relay_release_destination/SEED/vmd_progress_verified/view_relay.vmd"
    fi
fi

# Native WT predictor controls: immutable curated publication, not live job trees.
control_source=/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/dgx_wt_control_qualification_20261127/inspection_export_20261127
control_destination="$destination/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/dgx_wt_control_qualification_20261127/inspection_export_20261127"
if ssh "$remote" test -f "$control_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$control_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/columns/***' --exclude='**/*hessian*' \
        --exclude='**/*Hessian*' --exclude='**/private/***' \
        --exclude='**/__pycache__/***' --exclude='**/.*/***' \
        --include='*/' --include='*.pdb' --include='*.cif' \
        --include='*.pml' --include='*.py' --include='*.json' \
        --include='*.csv' --include='*.md' --include='*.mol2' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$control_source/" "$control_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$control_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Native WT controls: $control_destination/README.md"
        echo "PyMOL (cd there first): @load_all_controls.pml"
    fi
fi

# Current N-terminal relay publications: expanded178 representative120 and supplemental4.
# Source immutable reviewed checkpoints; laptop logical current paths stay stable.
relay_current_source=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K
relay_current_destination="$destination/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
# Deliberately uncapped: the main DCD is about 1.3 GiB, supplemental about 19 MiB.
# Print remote sizes before transfer; rsync reuses unchanged laptop payloads.
relay_current_rsync_args=(-rtpvz --safe-links --checksum)
if [[ $dry_run -eq 1 ]]; then relay_current_rsync_args+=(--dry-run); fi
for movie_relative in vmd_progress/current additional_sampling_20261126/vmd_progress/current; do
    movie_pointer="$relay_current_source/${movie_relative%/current}/latest_verified"
    if ! ssh "$remote" test -d "$movie_pointer"; then
        echo "Current verified relay movie is pending: $movie_pointer"
        continue
    fi
    movie_source=$(ssh "$remote" readlink -f "$movie_pointer")
    if [[ $movie_source != "$relay_current_source"/*/verified_* || $movie_source == *$'\n'* ]]; then
        echo "Invalid immutable movie publication path: $movie_source" >&2
        exit 1
    fi
    movie_destination="$relay_current_destination/$movie_relative"
    if ssh "$remote" test -f "$movie_source/SHA256SUMS.txt"; then
        echo "Relay transfer: main bundle ~1.3 GiB; supplemental bundle ~31 MiB."
        echo "Unchanged laptop files are reused: $movie_relative"
        if [[ $dry_run -eq 0 ]]; then mkdir -p "$movie_destination"; fi
        rsync "${relay_current_rsync_args[@]}" \
            --exclude='**/columns/***' --exclude='**/*hessian*' \
            --exclude='**/*Hessian*' --exclude='**/private/***' \
            --include='/README.md' --include='/coordinate_probe_*.in' \
            --include='/coordinate_probe_*.log' --include='/coordinate_probe_*.pdb' \
            --include='/manifest.json' --include='/path.dcd' --include='/path.parm7' \
            --include='/qm_indices.json' --include='/view_path.vmd' \
            --include='/view_all_samples.vmd' --include='/selection_manifest.json' \
            --include='/complete_native_source_manifest.json' \
            --include='/frozen_checkpoint_acceptance.json' \
            --include='/write_topology.in' --include='/write_topology.log' \
            --include='/write_trajectory.in' --include='/write_trajectory.log' \
            --include='/SHA256SUMS.txt' --exclude='*' \
            "$remote:$movie_source/" "$movie_destination/"
        if [[ $dry_run -eq 0 ]]; then
            verify_current_relay_movie "$movie_destination"
            echo "Current relay VMD: $movie_destination/view_path.vmd"
        fi
    fi
done

# Latest eligible-data PMF: exact small publication, excluding calculation caches.
relay_pmf_pointer="$relay_current_source/analysis/main100_continuation_20261127/current_ext100/current"
if ssh "$remote" test -d "$relay_pmf_pointer"; then
relay_pmf_source=$(ssh "$remote" readlink -f "$relay_pmf_pointer")
if [[ $relay_pmf_source != "$relay_current_source"/analysis/main100_continuation_20261127/current_ext100/checkpoint_* || $relay_pmf_source == *$'\n'* ]]; then
    echo "Invalid immutable PMF publication path: $relay_pmf_source" >&2
    exit 1
fi
relay_pmf_destination="$relay_current_destination/analysis/current_eligible_20261127"
if ssh "$remote" test -f "$relay_pmf_source/SHA256SUMS.txt"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$relay_pmf_destination"; fi
    rsync "${relay_current_rsync_args[@]}" \
        --exclude='*/' --exclude='*hessian*' --exclude='*Hessian*' \
        --exclude='*private*' --include='*.png' --include='*.json' \
        --include='*.npz' --include='*.py' --include='*.txt' --include='*.md' \
        --exclude='*' "$remote:$relay_pmf_source/" "$relay_pmf_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$relay_pmf_destination" && "${checksum[@]}" SHA256SUMS.txt)
        echo "Continuity-campaign PMF: $relay_pmf_destination/latest_pmf_comparison.png"
    fi
fi

else
    echo "Current eligible-data PMF publication is pending: $relay_pmf_pointer"
fi

# TS-ensemble six-model pilot: curated native/relaxed biological-numbered models.
six_model_relative=design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/six_model_controls_20261129/execution_attempt02/scoring_and_metrics_20261129/inspection
six_model_source="/data/jpc/covalent-enzyme-design/$six_model_relative"
six_model_destination="$destination/$six_model_relative"
if ssh "$remote" test -f "$six_model_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$six_model_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/columns/***' --exclude='**/private/***' \
        --exclude='**/__pycache__/***' --exclude='**/.*/***' \
        --include='*/' --include='*.pdb' --include='*.cif' \
        --include='*.pml' --include='*.py' --include='*.json' \
        --include='*.csv' --include='*.md' --include='*.png' --include='*.pdf' \
        --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$six_model_source/" "$six_model_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$six_model_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "TS-design native/relaxed models and metrics: $six_model_destination"
    fi
else
    echo "Six-model canonical inspection package is pending."
fi

# Additional calibration controls: optional immutable canonical inspection only.
calibration_base=/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot
for calibration_campaign in wt_msa_controls_20261127 wt_protein_template_controls_20261127; do
    calibration_source="$calibration_base/$calibration_campaign/inspection_export_20261127"
    calibration_destination="$destination/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/$calibration_campaign/inspection_export_20261127"
    if ssh "$remote" test -f "$calibration_source/MANIFEST.sha256"; then
        if [[ $dry_run -eq 0 ]]; then mkdir -p "$calibration_destination"; fi
        rsync "${vmd_rsync_args[@]}" \
            --exclude='**/columns/***' --exclude='**/*hessian*' \
            --exclude='**/*Hessian*' --exclude='**/private/***' \
            --exclude='**/__pycache__/***' --exclude='**/.*/***' \
            --include='*/' --include='*.pdb' --include='*.cif' \
            --include='*.pml' --include='*.py' --include='*.json' \
            --include='*.csv' --include='*.md' --include='*.mol2' \
            --include='MANIFEST.sha256' --exclude='*' \
            "$remote:$calibration_source/" "$calibration_destination/"
        if [[ $dry_run -eq 0 ]]; then
            (cd "$calibration_destination" && "${checksum[@]}" MANIFEST.sha256)
            echo "Calibration control inspection: $calibration_destination/README.md"
        fi
    else
        echo "Canonical calibration publication is pending: $calibration_campaign"
    fi
done

# Matched unrestrained template controls: atomic canonical before/after bundles.
for relaxation_case in af3_template_seed20261126 boltz_template_seed20261126; do
    relaxation_relative="design/nyl12_relay_ts_ensemble_20261126/broader_pilot/wt_protein_template_controls_20261127/amber_relaxation_20261127/$relaxation_case/postprocess"
    relaxation_source="/data/jpc/covalent-enzyme-design/$relaxation_relative"
    relaxation_destination="$destination/$relaxation_relative"
    if ssh "$remote" test -f "$relaxation_source/MANIFEST.sha256"; then
        if [[ $dry_run -eq 0 ]]; then mkdir -p "$relaxation_destination"; fi
        rsync "${vmd_rsync_args[@]}" \
            --exclude='**/columns/***' --exclude='**/*hessian*' \
            --exclude='**/*Hessian*' --exclude='**/private/***' \
            --exclude='**/__pycache__/***' --exclude='**/.*/***' \
            --include='*/' --include='*.pdb' --include='*.cif' \
            --include='*.pml' --include='*.py' --include='*.json' --include='*.csv' \
            --include='*.md' --include='MANIFEST.sha256' --exclude='*' \
            "$remote:$relaxation_source/" "$relaxation_destination/"
        if [[ $dry_run -eq 0 ]]; then
            (cd "$relaxation_destination" && "${checksum[@]}" MANIFEST.sha256)
            echo "Matched Amber before/after inspection: $relaxation_destination/README.md"
        fi
    else
        echo "Matched Amber inspection is pending: $relaxation_case"
    fi
done

# Current dated presentation: compact verified release, no calculation caches.
current_deck_relative=docs/presentations/nyl12_progress_20261130
current_deck_source="/data/jpc/covalent-enzyme-design/$current_deck_relative"
current_deck_destination="$destination/$current_deck_relative"
if ssh "$remote" test -f "$current_deck_source/DOWNLOAD.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$current_deck_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --include='/Nyl12_PA6_progress_20261130.pptx' \
        --include='/Nyl12_PA6_progress_20261130.pdf' \
        --include='/DOWNLOAD_README.md' --include='/DOWNLOAD.sha256' \
        --exclude='*' "$remote:$current_deck_source/" "$current_deck_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$current_deck_destination" && "${checksum[@]}" DOWNLOAD.sha256)
        echo "Current Nyl12 presentation: $current_deck_destination/Nyl12_PA6_progress_20261130.pptx"
    fi
fi

# Masked loop95/tail matched six-model calibration: published subset only.
mask95_source=/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_masked_loop95_designs_20261127/inspection_export_20261127
mask95_destination="$destination/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_masked_loop95_designs_20261127/inspection_export_20261127"
if ssh "$remote" test -f "$mask95_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$mask95_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/components/***' --exclude='**/columns/***' \
        --exclude='**/*hessian*' --exclude='**/*Hessian*' --exclude='**/private/***' \
        --include='*/' --include='*.pdb' --include='*.cif' --include='*.pml' \
        --include='*.py' --include='*.json' --include='*.csv' --include='*.md' \
        --include='*.mol2' --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$mask95_source/" "$mask95_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$mask95_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Six masked-template Boltz/Amber controls: $mask95_destination/README.md"
    fi
fi

# Corrected explicit-template-index six-case comparison: accepted immutable subset.

mask95repair_source=/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_masked_loop95_designs_20261127/template_alignment_repair01/inspection_export_20261127
mask95repair_destination="$destination/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_masked_loop95_designs_20261127/template_alignment_repair01/inspection_export_20261127"
if ssh "$remote" test -f "$mask95repair_source/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$mask95repair_destination"; fi
    rsync "${vmd_rsync_args[@]}" \
        --exclude='**/components/***' --exclude='**/columns/***' \
        --exclude='**/*hessian*' --exclude='**/*Hessian*' --exclude='**/private/***' \
        --include='*/' --include='*.pdb' --include='*.cif' --include='*.pml' \
        --include='*.py' --include='*.json' --include='*.csv' --include='*.md' \
        --include='*.mol2' --include='*.yaml' --include='MANIFEST.sha256' --exclude='*' \
        "$remote:$mask95repair_source/" "$mask95repair_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$mask95repair_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Six masked-template Boltz/Amber controls: $mask95repair_destination/README.md"
    fi
fi

# Verified post5ps supplemental viewers and paired index (mainmovie unchanged).
echo "Supplemental viewers: complete checksummed post5ps selections"
for supplemental_relative in qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/vmd_progress/eligible_post5ps_15ps_checkpoint01 qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/mixing_checks_20261127/vmd_progress/eligible_post5ps_10ps_checkpoint01 qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/supplemental_movies_post5ps_prepare_20261127/accepted_inspection_index; do
    supplemental_source="/data/jpc/covalent-enzyme-design/$supplemental_relative"
    supplemental_destination="$destination/$supplemental_relative"
    if ssh "$remote" test -f "$supplemental_source/SHA256SUMS.txt"; then
        echo "Supplemental VMD transfer: $supplemental_relative"
        if [[ $dry_run -eq 0 ]]; then mkdir -p "$supplemental_destination"; fi
        # Verified DCDs exceed the generic 100 MB cap; transfer the complete bundle.
        rsync "${relay_current_rsync_args[@]}" \
            --exclude="**/private/***" --exclude="**/columns/***" \
            --exclude="**/*hessian*" --include="*/" --include="*.dcd" \
            --include="*.parm7" --include="*.vmd" --include="*.json" \
            --include="*.csv" --include="*.md" --include="*.txt" --exclude="*" \
            "$remote:$supplemental_source/" "$supplemental_destination/"
        if [[ $dry_run -eq 0 ]]; then
            if ! (cd "$supplemental_destination" && "${checksum[@]}" SHA256SUMS.txt); then
                echo "Supplemental VMD checksum verification failed: $supplemental_destination" >&2
                exit 1
            fi
        fi
    else
        echo "Supplemental publication pending: $supplemental_relative"
    fi
done

# Matched predictor-quality controls: complete immutable canonical models.
quality_review_relative=design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_lightning_quality_20261128/review_20261129
quality_review_source="/data/jpc/covalent-enzyme-design/$quality_review_relative"
quality_review_destination="$destination/$quality_review_relative"
if ssh "$remote" test -f "$quality_review_source/canonical_models/MANIFEST.sha256"; then
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$quality_review_destination/canonical_models"; fi
    rsync "${relay_current_rsync_args[@]}" \
        "$remote:$quality_review_source/canonical_models/" "$quality_review_destination/canonical_models/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$quality_review_destination/canonical_models" && "${checksum[@]}" MANIFEST.sha256)
        echo "Matched Boltz/Lightning canonical controls: $quality_review_destination/canonical_models/README.md"
    fi
    rsync "${relay_current_rsync_args[@]}" --exclude='*/' \
        --include='comparison.md' --include='models.csv' --include='sites.csv' \
        --include='models.json' --include='sites.json' --include='summary.json' \
        --include='geometry_failures.json' --include='native_protocol_audit.json' \
        --exclude='*' "$remote:$quality_review_source/" "$quality_review_destination/"
    if ssh "$remote" test -d "$quality_review_source/wt_msa_crossover"; then
        if [[ $dry_run -eq 0 ]]; then mkdir -p "$quality_review_destination/wt_msa_crossover"; fi
        rsync "${relay_current_rsync_args[@]}" --exclude='*/' \
            --include='partial_review.md' --include='partial_review.json' \
            --include='final_review.md' --include='final_review.json' --exclude='*' \
            "$remote:$quality_review_source/wt_msa_crossover/" "$quality_review_destination/wt_msa_crossover/"
    fi
fi
# End matched predictor-quality controls.

# Accepted WT/d11/d28 endpoints: additive aliases, six models, explicit file list.
lead_alias_relative=analysis/design_review_20261130_afternoon/lead_alias_inspection_v2
lead_alias_source="/data/jpc/covalent-enzyme-design/$lead_alias_relative"
lead_alias_destination="$destination/$lead_alias_relative"
if ssh "$remote" test -f "$lead_alias_source/MANIFEST.sha256"; then
    lead_alias_files=$(ssh "$remote" cat "$lead_alias_source/TRANSFER_FILES.txt")
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$lead_alias_destination"; fi
    rsync "${relay_current_rsync_args[@]}" \
        --files-from=<(printf '%s\n' "$lead_alias_files") \
        "$remote:$lead_alias_source/" "$lead_alias_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$lead_alias_destination" && "${checksum[@]}" MANIFEST.sha256)
        echo "Accepted WT/d11/d28 aliases and PyMOL scenes: $lead_alias_destination/README.md"
    fi
fi


# Immutable, accepted matching 200-refit canonical relay uncertainty publication.
relay_ci_relative=qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/morning_latest_canonical_20261130/warm_start_missing26_publication_attempt01/publication
relay_ci_source="/data/jpc/covalent-enzyme-design/$relay_ci_relative"
relay_ci_destination="$destination/$relay_ci_relative"
if ssh "$remote" test -f "$relay_ci_source/DOWNLOAD.sha256"; then
    relay_ci_files=$(ssh "$remote" cat "$relay_ci_source/TRANSFER_FILES.txt")
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$relay_ci_destination"; fi
    rsync "${relay_current_rsync_args[@]}" \
        --files-from=<(printf '%s\n' "$relay_ci_files") \
        "$remote:$relay_ci_source/" "$relay_ci_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$relay_ci_destination" && "${checksum[@]}" DOWNLOAD.sha256)
        echo "Matching canonical relay PMF with conditional intervals: $relay_ci_destination/relay_full_path_conditional_CI.png"
    fi
fi


# Completed expanded relay point fit; matching new-pool confidence intervals pending.
relay_expanded_relative=qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/expanded_joint_collection_20261130/returned03/checkpoints/final192_all_eligible
relay_expanded_source="/data/jpc/covalent-enzyme-design/$relay_expanded_relative"
relay_expanded_destination="$destination/$relay_expanded_relative"
relay_expanded_files=$(ssh "$remote" cat "$relay_expanded_source/TRANSFER_FILES.txt")
if [[ $dry_run -eq 0 ]]; then mkdir -p "$relay_expanded_destination"; fi
rsync "${relay_current_rsync_args[@]}" \
    --files-from=<(printf '%s\n' "$relay_expanded_files") \
    "$remote:$relay_expanded_source/" "$relay_expanded_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$relay_expanded_destination" && "${checksum[@]}" DOWNLOAD.sha256)
    echo "Expanded relay PMF (192 histories; new-pool intervals pending): $relay_expanded_destination/relay_full_path.png"
fi


# Sequence-level structural shortlist, matched WT and diversity-aware draft panels.
design_ranking_relative=analysis/nyl12_design_ranking_20261130/run04
design_ranking_source="/data/jpc/covalent-enzyme-design/$design_ranking_relative"
design_ranking_destination="$destination/$design_ranking_relative"
design_ranking_files=$(ssh "$remote" cat "$design_ranking_source/TRANSFER_FILES.txt")
if [[ $dry_run -eq 0 ]]; then mkdir -p "$design_ranking_destination"; fi
rsync "${relay_current_rsync_args[@]}" \
    --files-from=<(printf '%s\n' "$design_ranking_files") \
    "$remote:$design_ranking_source/" "$design_ranking_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$design_ranking_destination" && "${checksum[@]}" DOWNLOAD.sha256)
    echo "Nyl12 sequence-level structural shortlist: $design_ranking_destination/shortlist.csv"
fi

# All current qualified design models, private curated immutable snapshot.
pull_current_designs
pull_tier_a_review
pull_paired_design_ranking
pull_design_review pymol
pull_design_review tables


# Historical source-validated direct55ps point, overlap, halves and completed200-refit CI.
direct55_relative=qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/umbrella_sampling/analysis/current55ps_20261201
direct55_source="/data/jpc/covalent-enzyme-design/$direct55_relative"
direct55_destination="$destination/$direct55_relative"
direct55_files=$(ssh "$remote" cat "$direct55_source/TRANSFER_FILES.txt")
if [[ $dry_run -eq 0 ]]; then mkdir -p "$direct55_destination"; fi
rsync "${relay_current_rsync_args[@]}" \
    --files-from=<(printf '%s\n' "$direct55_files") \
    "$remote:$direct55_source/" "$direct55_destination/"
if [[ $dry_run -eq 0 ]]; then
    (cd "$direct55_destination" && "${checksum[@]}" DOWNLOAD.sha256)
    echo "Historical direct55ps conditional PMF (200-refit uncertainty complete): $direct55_destination/direct55_pmf_review.png"
fi

# Latest complete DIRECT60–100ps packet; source index binds point and CI hashes.
direct_auto_index=/data/jpc/covalent-enzyme-design/analysis/direct_auto_checkpoints_20261202/run01/latest_complete.json
if ssh "$remote" test -f "$direct_auto_index"; then
    direct_auto_packet=$(ssh "$remote" python3 - "$direct_auto_index" <<'PY'
import hashlib
import json
from pathlib import Path
import sys

index = Path(sys.argv[1])
latest = json.loads(index.read_text())
horizon = latest["horizon_ps"]
if type(horizon) is not int or horizon not in range(60, 101, 5):
    raise ValueError("Unapproved DIRECT checkpoint horizon")
source = Path(latest["publication"])
if source.resolve() != (index.parent / f"returned_{horizon:03d}ps").resolve():
    raise ValueError("DIRECT publication is outside its indexed checkpoint")

def sha(path: Path) -> str:
    """Hash one manifest-listed publication payload."""
    return hashlib.sha256(path.read_bytes()).hexdigest()

manifest_path = source / "publication_manifest.json"
if sha(manifest_path) != latest["manifest_sha256"]:
    raise ValueError("DIRECT latest manifest identity differs")
files = json.loads(manifest_path.read_text())
for name, expected in files.items():
    if Path(name).name != name or sha(source / name) != expected:
        raise ValueError("DIRECT publication payload differs: " + name)
acceptance = json.loads((source / "acceptance.json").read_text())
if (acceptance["horizon_ps"] != horizon or acceptance["replicates"] != 200
        or acceptance["point_sha256"] != latest["point_sha256"]
        or acceptance["CI_sha256"] != latest["CI_sha256"]
        or files["point.json"] != latest["point_sha256"]
        or files["ci200.json"] != latest["CI_sha256"]):
    raise ValueError("DIRECT point/CI acceptance identities differ")
print(source)
print(horizon)
for name, expected in {**files, "publication_manifest.json": sha(manifest_path),
                       "acceptance.json": sha(source / "acceptance.json")}.items():
    print(expected + "  " + name)
PY
)
    direct_auto_source=$(printf '%s\n' "$direct_auto_packet" | sed -n '1p')
    direct_auto_horizon=$(printf '%s\n' "$direct_auto_packet" | sed -n '2p')
    direct_auto_relative=${direct_auto_source#/data/jpc/covalent-enzyme-design/}
    direct_auto_destination="$destination/$direct_auto_relative"
    if [[ $dry_run -eq 0 ]]; then mkdir -p "$direct_auto_destination"; fi
    rsync "${relay_current_rsync_args[@]}" \
        --files-from=<(printf '%s\n' "$direct_auto_packet" | awk 'NR > 2 {print $2}') \
        "$remote:$direct_auto_source/" "$direct_auto_destination/"
    if [[ $dry_run -eq 0 ]]; then
        (cd "$direct_auto_destination" && "${checksum[@]}" \
            <(printf '%s\n' "$direct_auto_packet" | tail -n +3))
        echo "Latest complete DIRECT${direct_auto_horizon}ps point/overlap/halves/200-refit CI: $direct_auto_destination/direct_conditional_CI.png"
    fi
else
    echo "Automatic DIRECT60–100ps complete publication pending; historical55ps remains available."
fi
