"""Export an approved representative selection without changing any pointer."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from select_frames import select_frames

WORK = Path(__file__).resolve().parent
CAMPAIGN = WORK.parents[1]
QUALIFIED = CAMPAIGN / "analysis/opening_binding_diagnosis_20261129/viewer_fix"
sys.path.insert(0, str(QUALIFIED))
from movie_checks import concatenate, full_tcl, sha  # noqa: E402

DISTANCES = ["r_c_og1", "r_c_n", "r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1"]


def plan(source: Path, cache: Path, targets: Path, evidence: Path) -> dict:
    """Write a complete scored selection proposal before any payload export."""
    manifest = json.loads((source / "manifest.json").read_text())
    target = json.loads(targets.read_text())
    pool = np.array([r["frozen_PMF_dataset_row0based"] for r in manifest["frame_plan"]])
    with np.load(cache) as native:
        bgp = native["s"][pool]
        distances = np.column_stack([native[k][pool] for k in DISTANCES])
    if target["distance_keys"] != DISTANCES:
        raise ValueError("Target distance order differs")
    chosen, scores, bins = select_frames(
        pool,
        bgp,
        distances,
        np.asarray(target["edges"]),
        np.asarray(target["weighted_medians_A"]),
        np.asarray(target["scale_A"]),
        target["frames_per_bin"],
    )
    selected = set(chosen.tolist())
    rows = []
    for i, row in enumerate(manifest["frame_plan"]):
        rows.append(
            dict(
                cached_frame0based=i,
                pool_row0based=int(pool[i]),
                bin0based=int(bins[i]),
                true_BGP_s=float(bgp[i]),
                standardized_squared_distance=float(scores[i]),
                distances_A=distances[i].tolist(),
                selected=i in selected,
                reason="nearest conditional target"
                if i in selected
                else "outside per-bin nearest-target quota",
            )
        )
    result = dict(
        source_bundle=str(source),
        source_manifest_sha256=sha(source / "manifest.json"),
        native_cache=str(cache),
        native_cache_sha256=sha(cache),
        targets=str(targets),
        targets_sha256=sha(targets),
        distance_keys=DISTANCES,
        target=target,
        selected_cached_frames0based=chosen.tolist(),
        selected_count=len(chosen),
        full_cached_count=len(pool),
        selected_and_omitted=rows,
        first_selected=rows[int(chosen[0])],
        semantics="ILLUSTRATIVE representative downsampling, not weighted population or continuous dynamics; no interpolation or geometric filtering",
    )
    evidence.mkdir(exist_ok=True)
    (evidence / "selection_proposal.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    return result


def export(proposal: Path, output: Path, evidence: Path, approved_sha: str) -> None:
    """Copy approved selected records and retain whole-loader fixture evidence."""
    if sha(proposal) != approved_sha:
        raise ValueError("Selection proposal differs from approved digest")
    p = json.loads(proposal.read_text())
    source = Path(p["source_bundle"])
    if sha(source / "manifest.json") != p["source_manifest_sha256"]:
        raise ValueError("Source manifest changed")
    old = json.loads((source / "manifest.json").read_text())
    for name, digest in old["file_sha256"].items():
        if sha(source / name) != digest:
            raise ValueError(f"Source payload changed: {name}")
    provenance = json.loads((QUALIFIED / "source_provenance.json").read_text())
    for path, digest in provenance["source_sha256"].items():
        if sha(Path(path)) != digest:
            raise ValueError(f"Qualified source changed: {path}")
    frames = []
    for out_index, cached in enumerate(p["selected_cached_frames0based"]):
        row = dict(old["frame_plan"][cached])
        row.update(
            output_frame0based=out_index,
            host="cache",
            local_frame0based=cached,
            full_sampling_frame0based=cached,
        )
        frames.append(row)
    if any(a["true_BGP_s"] > b["true_BGP_s"] for a, b in zip(frames, frames[1:])):
        raise ValueError("True BGP backstep")
    if (
        frames[0]["frozen_PMF_dataset_row0based"]
        != p["first_selected"]["pool_row0based"]
    ):
        raise ValueError("Frame zero identity mismatch")
    output.mkdir()
    for name in ["path.parm7", "qm_indices.json"]:
        shutil.copy2(source / name, output / name)
    coordinate = concatenate(
        {"cache": source / "path.dcd"}, frames, output / "path.dcd", old["atoms"]
    )
    for frame, cached in zip(frames, p["selected_cached_frames0based"]):
        if (
            frame["DCD_frame_records_sha256"]
            != old["frame_plan"][cached]["DCD_frame_records_sha256"]
        ):
            raise ValueError("Native record identity changed")
    text = (source / "view_path.vmd").read_text()
    text = text.replace("set initial_frame 29", "set initial_frame 0")
    text = "\n".join(
        line
        for line in text.splitlines()
        if not line.startswith("if {[info exists ::neb_us_movie::all_samples]")
    )
    text = text.replace(
        "true BGP s; illustrative bound initial view",
        "ILLUSTRATIVE representative path; true BGP s",
    )
    text = (
        text.replace(
            next(
                line
                for line in text.splitlines()
                if line.startswith('puts "POOLED US ENSEMBLE')
            ),
            f'puts "ILLUSTRATIVE representative US path: {len(frames)} native snapshots; actual bound frame0; not populations or continuous dynamics"',
        )
        + "\n"
    )
    text = text.replace(
        "get numframes] != 2752", f"get numframes] != {len(frames)}"
    ).replace("expected 2752,", f"expected {len(frames)},")
    (output / "view_path.vmd").write_text(text)
    readme = f"""ILLUSTRATIVE representative US path\n\n{len(frames)} native snapshots chosen by fixed-bin full-pool MBAR-weighted conditional five-distance targets. Actual frame0 is the separately verified bound ES sample; rewind returns to that physical sample. This is illustrative downsampling, not weighted populations, kinetics, or a continuous reaction. No interpolation, forced monotonic physical distance, coordinate modification or hidden geometry filter. Native full sampling and all PMF rows remain unchanged.\n\nFull US sampling archive: {source}\nSelection rules, all selected/omitted cached IDs: selection_manifest.json\nLaunch: vmd -e view_path.vmd\n"""
    (output / "README.md").write_text(readme)
    shutil.copy2(proposal, output / "selection_manifest.json")
    full_tcl(
        output,
        QUALIFIED / "test_neb_us_movie_loading.py",
        evidence / "viewer_fixture.log",
        old["atoms"],
        len(frames),
    )
    driver = evidence / "viewer_fixture.tcl"
    with driver.open("a") as stream:
        stream.write(
            "\nif {$::mock::frame != 0} {error {Wrong initial frame}}\nmolinfo $::neb_us_movie::molecule set frame 0\nif {$::mock::frame != 0} {error {Wrong rewind frame}}\nputs ACTUAL_FRAME0_AND_REWIND_OK\n"
        )
    test = subprocess.run(
        ["tclsh", str(driver)], capture_output=True, text=True, check=True
    )
    (evidence / "viewer_fixture.log").write_text(test.stdout + test.stderr)
    result = dict(
        frames=len(frames),
        atoms=old["atoms"],
        frame_plan=frames,
        coordinate_verification=coordinate,
        trajectory_semantics=p["semantics"],
        full_sampling_bundle=str(source),
        selection_proposal_sha256=approved_sha,
        actual_initial_frame0based=0,
        true_BGP_backsteps=0,
        native_VMD_rendered=False,
        complete_Tcl_fixture_passed=True,
    )
    result["file_sha256"] = {x.name: sha(x) for x in output.iterdir() if x.is_file()}
    (output / "manifest.json").write_text(json.dumps(result, indent=2) + "\n")
    (output / "SHA256SUMS.txt").write_text(
        "".join(
            f"{sha(x)}  {x.name}\n" for x in sorted(output.iterdir()) if x.is_file()
        )
    )
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=output, check=True)
    (evidence / "preparation_acceptance.json").write_text(
        json.dumps(result | {"frame_plan": "see manifest"}, indent=2) + "\n"
    )


def main() -> None:
    """Expose separate planning and explicitly approved export operations."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    planning = sub.add_parser("plan")
    for key in ["source", "cache", "targets", "evidence"]:
        planning.add_argument("--" + key, type=Path, required=True)
    exporting = sub.add_parser("export")
    for key in ["proposal", "output", "evidence"]:
        exporting.add_argument("--" + key, type=Path, required=True)
    exporting.add_argument("--approved-sha", required=True)
    args = vars(parser.parse_args())
    mode = args.pop("mode")
    (plan if mode == "plan" else export)(**args)


if __name__ == "__main__":
    main()
