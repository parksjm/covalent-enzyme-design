"""Reorder unchanged US frames by frozen BGP s and set an illustrative view."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
from movie_checks import concatenate, full_tcl, sha
from ordering import decoded_features, stable_order

ROOT = Path(__file__).resolve().parents[8]
WORK = Path(__file__).resolve().parent


def frame_order(
    rows: list[dict], bgp: np.ndarray, candidate_row: int
) -> tuple[np.ndarray, int]:
    """Return stable true-BGP permutation and exact candidate's new index."""
    order = stable_order(bgp[[r["frozen_PMF_dataset_row0based"] for r in rows]])
    candidates = [
        i
        for i, j in enumerate(order)
        if rows[j]["frozen_PMF_dataset_row0based"] == candidate_row
    ]
    if len(candidates) != 1:
        raise ValueError("Illustrative bound reference must occur exactly once")
    return order, candidates[0]


def viewer_text(text: str, initial: int, frames: int) -> str:
    """Keep established scene and apply explicit checked initial view at the end."""
    needle = "mol top $molid; mol on $molid; display update"
    if text.count(needle) != 1:
        raise ValueError("Unexpected qualified loader finalization")
    initialization = f"""set initial_frame {initial}
if {{[info exists ::neb_us_movie::all_samples] && $::neb_us_movie::all_samples}} {{set initial_frame 0}}
molinfo $molid set frame $initial_frame
if {{[molinfo $molid get frame] != $initial_frame}} {{error {{Could not activate requested initial view}}}}
puts "POOLED US ENSEMBLE, not continuous reaction; illustrative bound initial view={initial}; all {frames} frames retained; all_samples starts at 0; active frame=$initial_frame"
"""
    text = text.replace(needle, initialization + needle)
    text = text.replace(
        "Relay all122: globally ordered actual s",
        "Relay pooled US: true BGP s; illustrative bound initial view",
    )
    return (
        "\n".join(
            line
            for line in text.splitlines()
            if not line.startswith('puts "RELAY FROZEN POOL:')
        )
        + "\n"
    )


def fixture(
    bundle: Path, initial: int, alternate: bool, atoms: int, frames: int
) -> None:
    """Run frozen whole-script fixture, additionally assert final active frame."""
    log = WORK / ("all_samples_fixture.log" if alternate else "bound_fixture.log")
    full_tcl(bundle, WORK / "test_neb_us_movie_loading.py", log, atoms, frames)
    driver = log.with_suffix(".tcl")
    text = driver.read_text()
    text = text.replace(
        "puts FULL_VIEWER_TCL_OK",
        f"if {{$::mock::frame != {initial}}} {{error {{Wrong final initial frame}}}}\nputs FULL_VIEWER_TCL_OK",
    )
    if alternate:
        text = text.replace(
            str(bundle / "view_path.vmd"), str(bundle / "view_all_samples.vmd")
        )
    driver.write_text(text)
    result = subprocess.run(
        ["tclsh", str(driver)], capture_output=True, text=True, check=True
    )
    log.write_text(result.stdout + result.stderr)


def prepare(
    old: Path,
    frame_cache: Path,
    candidate_metrics: Path,
    candidate_row: int,
    output: Path,
    expected_initial: int,
    config: dict,
) -> None:
    """Prepare and fully verify a new immutable bundle without pointer promotion."""
    previous = json.loads((old / "manifest.json").read_text())
    for name, digest in previous["file_sha256"].items():
        if sha(old / name) != digest:
            raise ValueError(f"Prior immutable payload changed: {name}")
    expected_frames = config["expected_frames"]
    expected_atoms = config["expected_atoms"]
    if (previous["frames"], previous["atoms"], previous["independent_histories"]) != (
        expected_frames,
        expected_atoms,
        config["expected_histories"],
    ):
        raise ValueError("Source scope differs from explicitly approved release config")
    candidates = json.loads(candidate_metrics.read_text())["top10"]
    selected = [
        r for r in candidates if int(r["frozen_PMF_dataset_row0based"]) == candidate_row
    ]
    if len(selected) != 1:
        raise ValueError(
            "Candidate must occur once in explicit audited geometry evidence"
        )
    metric = selected[0]
    if not (
        0 <= float(metric["bgp_s"]) < config["first_BGP_bin_upper"]
        and float(metric["phi_deg"]) > 0
        and 95 <= float(metric["bd_deg"]) <= 125
        and 2.5 <= float(metric["og1_c_A"]) <= 3.5
        and max(float(metric["oxygen_phe_n_A"]), float(metric["oxygen_asn_nd2_A"]))
        <= 3.5
    ):
        raise ValueError("Illustrative ES geometry/first BGP bin gates failed")
    native = np.load(frame_cache)
    reference = json.loads((WORK / "reference_manifest.json").read_text())
    q = decoded_features(old / "path.dcd", reference["original_atom_ids_1based"])
    rows = previous["frame_plan"]
    pool = np.array([r["frozen_PMF_dataset_row0based"] for r in rows])
    delta = float(np.max(np.abs(q - native["q"][pool])))
    if delta > 5e-5 or len(rows) != expected_frames:
        raise ValueError(f"Frozen source/native CV mismatch {delta}")
    order, initial = frame_order(rows, native["s"], candidate_row)
    if initial != expected_initial:
        raise ValueError(f"Candidate index changed: {initial}; lead review required")
    frames = []
    for index, j in enumerate(order):
        row = dict(rows[j])
        p = row["frozen_PMF_dataset_row0based"]
        row.update(
            prior_movie_frame0based=int(j),
            output_frame0based=index,
            host="cache",
            local_frame0based=int(j),
            hard_projected_s=float(native["hard"][p]),
            true_BGP_s=float(native["s"][p]),
            actual_projected_s=float(native["s"][p]),
            frozen_PMF_projected_s=float(native["s"][p]),
        )
        frames.append(row)
    bundle = output
    bundle.mkdir()
    for name in ["path.parm7", "qm_indices.json"]:
        shutil.copy2(old / name, bundle / name)
    evidence = concatenate(
        {"cache": old / "path.dcd"}, frames, bundle / "path.dcd", previous["atoms"]
    )
    decoded = decoded_features(
        bundle / "path.dcd", reference["original_atom_ids_1based"]
    )
    if not np.array_equal(decoded, q[order]):
        raise ValueError("Reordered native CV coordinates changed")
    if sorted(r["DCD_frame_records_sha256"] for r in frames) != sorted(
        r["DCD_frame_records_sha256"] for r in rows
    ):
        raise ValueError("Physical frame record identity set changed")
    s = np.array([r["true_BGP_s"] for r in frames])
    if np.any(np.diff(s) < 0):
        raise ValueError("True BGP backstep")
    (bundle / "view_path.vmd").write_text(
        viewer_text((old / "view_path.vmd").read_text(), initial, expected_frames)
    )
    (
        bundle / "view_all_samples.vmd"
    ).write_text("""# Explicit complete-ensemble view, including all rare lower-index snapshots.
namespace eval ::neb_us_movie {variable all_samples 1}
source [file join [file dirname [file normalize [info script]]] view_path.vmd]
set ::neb_us_movie::all_samples 0
""")
    fixture(bundle, initial, False, expected_atoms, expected_frames)
    fixture(bundle, 0, True, expected_atoms, expected_frames)
    manifest = dict(previous)
    manifest.update(
        frame_plan=frames,
        prior_verified_bundle=str(old),
        coordinate_verification=evidence,
        publication_utc=datetime.now(timezone.utc).isoformat(),
        trajectory_semantics="pooled biased US ensemble sorted by true frozen BGP s, not a continuous reaction",
        illustrative_viewer_initialization=dict(
            frame0based=initial,
            pool_row0based=candidate_row,
            purpose="illustrative bound ES example within first BGP bin; not filtering or a population claim",
            all_samples_frame0based=0,
            all_frames_retained=True,
        ),
        ordering=dict(
            coordinate="true BGP frames.npz[s]; not hard-polyline extrapolation",
            hard_coordinate_field="hard_projected_s",
            stable_ties="prior movie order",
            minimum_s=float(s.min()),
            maximum_s=float(s.max()),
            corrected_backward_steps=0,
            permutation_bijective=True,
            all_frames_redecoded=True,
            maximum_CV_difference_from_PMF_dataset_A=delta,
        ),
        frozen_BGP_frames_sha256=sha(frame_cache),
        candidate_geometry_evidence_sha256=sha(candidate_metrics),
        candidate_geometry=metric,
    )
    (bundle / "README.md").write_text(config["readme"])
    payload = [
        "path.parm7",
        "path.dcd",
        "qm_indices.json",
        "view_path.vmd",
        "view_all_samples.vmd",
        "README.md",
    ]
    manifest["file_sha256"] = {n: sha(bundle / n) for n in payload}
    (bundle / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(
            f"{sha(p)}  {p.name}\n" for p in sorted(bundle.iterdir()) if p.is_file()
        )
    )
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=bundle, check=True)
    pull = (ROOT / "scripts/pull_nyl12_inspection.sh").read_text()
    start = pull.index(
        '        rsync "${relay_current_rsync_args[@]}"',
        pull.index("for movie_relative in"),
    )
    end = pull.index("        if [[ $dry_run -eq 0 ]]", start)
    command = pull[start:end].replace(
        '"${relay_current_rsync_args[@]}"', "-rt --safe-links --checksum"
    )
    command = command.replace(
        '"$remote:$movie_source/" "$movie_destination/"',
        '"$movie_source/" "$movie_destination/"',
    )
    transfer = WORK / "standalone_pull_check"
    transfer.mkdir()
    result = subprocess.run(
        ["bash", "-c", command],
        env=dict(os.environ, movie_source=str(bundle), movie_destination=str(transfer)),
        capture_output=True,
        text=True,
        check=True,
    )
    (WORK / "actual_pull_filter_test.log").write_text(result.stdout + result.stderr)
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=transfer, check=True)
    if {p.name for p in bundle.iterdir()} != {p.name for p in transfer.iterdir()}:
        raise ValueError("Actual pull omitted payload")
    (WORK / "preparation_acceptance.json").write_text(
        json.dumps(
            dict(
                accepted=True,
                frames=expected_frames,
                atoms=expected_atoms,
                default_frame0based=initial,
                all_frame_records_identical=True,
                true_BGP_backsteps=0,
                native_CV_max_error_A=delta,
                full_Tcl_and_actual_pull_passed=True,
                native_VMD_rendered=False,
                manifest_sha256=sha(bundle / "manifest.json"),
                checksums_sha256=sha(bundle / "SHA256SUMS.txt"),
            ),
            indent=2,
        )
        + "\n"
    )


def main() -> None:
    """Prepare an explicit audited replay; never promote current pointers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-config", type=Path, required=True)
    parser.add_argument("--approved-config-sha256", required=True)
    parser.add_argument("--source-bundle", type=Path, required=True)
    parser.add_argument("--true-frame-cache", type=Path, required=True)
    parser.add_argument("--candidate-metrics", type=Path, required=True)
    parser.add_argument("--candidate-row", type=int, required=True)
    parser.add_argument("--expected-initial-frame", type=int, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    args = parser.parse_args()
    if sha(args.release_config) != args.approved_config_sha256:
        raise ValueError("Release config digest differs from explicit approval")
    config = json.loads(args.release_config.read_text())
    for path, key in [
        (args.source_bundle / "manifest.json", "source_manifest_sha256"),
        (args.true_frame_cache, "true_frame_cache_sha256"),
        (args.candidate_metrics, "candidate_metrics_sha256"),
    ]:
        if sha(path) != config[key]:
            raise ValueError(f"Approved release input identity changed: {path}")
    if (args.candidate_row, args.expected_initial_frame) != (
        config["candidate_row"],
        config["expected_initial_frame"],
    ):
        raise ValueError("Candidate differs from explicitly approved release config")
    prepare(
        args.source_bundle.resolve(),
        args.true_frame_cache.resolve(),
        args.candidate_metrics.resolve(),
        args.candidate_row,
        args.output_directory.resolve(),
        args.expected_initial_frame,
        config,
    )


if __name__ == "__main__":
    main()
