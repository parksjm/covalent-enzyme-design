"""Verify cached/native snapshots against a frozen pool and publish atomically."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil

import numpy as np

from movie_checks import concatenate, full_tcl, sha
from ordering import decoded_features, projected_s, stable_order
from run_refresh import BASE, ROOT, WORK, journal, run


def publish(plan: dict, publication_name: str) -> None:
    """Validate all physical frames, standalone transfer, and immutable publication."""
    journal(
        "intent",
        "Verify cached/native payload identities; map each source/time to frozen PMF row; recompute physical CVs and stable global actual-s order",
    )
    freeze = Path(plan["freeze_dir"])
    sources_path = freeze / "sources.json"
    if sha(sources_path) != plan["frozen_sources_sha256"]:
        raise ValueError("Frozen source pool changed")
    sources = json.loads(sources_path.read_text())
    data = np.load(freeze / "dataset.npz")
    reference = json.loads((WORK / "reference_manifest.json").read_text())
    old = Path(plan["old_bundle"])
    previous = json.loads((old / "manifest.json").read_text())
    for name, digest in previous["file_sha256"].items():
        if sha(old / name) != digest:
            raise ValueError(f"Immutable prior payload changed: {name}")
    native = json.loads((WORK / "export_azalea/manifest.json").read_text())
    new_dcd = WORK / "export_azalea/part.dcd"
    if sha(new_dcd) != native["trajectory_sha256"]:
        raise ValueError("Native stripped trajectory identity changed")
    offsets = np.r_[0, np.cumsum(data["counts"])]
    states = {s["state_id"]: (i, s) for i, s in enumerate(sources["states"])}
    accepted_receipts = {
        (p["state_id"], p["receipt_sha256"]) for p in sources["proofs"]
    }
    frames = []
    parts = {"cache": old / "path.dcd", "new": new_dcd}
    for host, rows in [
        ("cache", previous["frame_plan"]),
        ("new", native["frame_plan"]),
    ]:
        for index, source in enumerate(rows):
            row = dict(source)
            if (row["state_id"], row["receipt_sha256"]) not in accepted_receipts:
                raise ValueError("Snapshot receipt absent from accepted frozen pool")
            row["prior_movie_frame0based"] = index if host == "cache" else None
            row["native_host"] = source["host"]
            row.update(host=host, local_frame0based=index)
            state_index, state = states[row["state_id"]]
            local = (
                round((row["production_time_ps"] - state["discard_once_ps"]) / 0.05) - 1
            )
            if not 0 <= local < data["counts"][state_index]:
                raise ValueError("Snapshot outside accepted post-discard freeze")
            row["frozen_PMF_dataset_row0based"] = int(offsets[state_index] + local)
            frames.append(row)
    q = np.vstack(
        [
            decoded_features(parts[k], reference["original_atom_ids_1based"])
            for k in ["cache", "new"]
        ]
    )
    expected = data["q"][[r["frozen_PMF_dataset_row0based"] for r in frames]]
    delta = float(np.max(np.abs(q - expected)))
    if delta > 5e-5 or len(frames) != plan["expected_frames"]:
        raise ValueError(f"Frozen source CV mismatch or frame count mismatch: {delta}")
    s = projected_s(q, sources["config"])
    permutation = stable_order(s)
    frames = [frames[i] for i in permutation]
    for index, row in enumerate(frames):
        source_index = permutation[index]
        row.update(
            output_frame0based=index,
            actual_projected_s=float(s[source_index]),
            decoded_q_acyl_q_act_q_del_A=q[source_index].tolist(),
        )
    bundle = WORK / "publication_pending"
    bundle.mkdir()
    for name in ["path.parm7", "qm_indices.json"]:
        shutil.copy2(old / name, bundle / name)
    evidence = concatenate(parts, frames, bundle / "path.dcd", previous["atoms"])
    decoded = decoded_features(
        bundle / "path.dcd", reference["original_atom_ids_1based"]
    )
    actual_s = projected_s(decoded, sources["config"])
    if not np.array_equal(decoded, q[permutation]) or np.any(np.diff(actual_s) < 0):
        raise ValueError("Final all-frame physical ordering verification failed")
    if len(
        {(r["state_id"], r["path"], r["source_frame1based"]) for r in frames}
    ) != len(frames):
        raise ValueError("Duplicate physical source frames")
    text = (old / "view_path.vmd").read_text()
    text = text.replace(
        f"get numframes] != {previous['frames']}",
        f"get numframes] != {len(frames)}",
    ).replace(
        f"frame count: expected {previous['frames']},",
        f"frame count: expected {len(frames)},",
    )
    text = (
        "\n".join(
            line
            for line in text.splitlines()
            if not line.startswith('puts "RELAY ALL122:')
            and not line.startswith('puts "SORDER VERIFIED:')
        )
        + "\n"
    )
    text += f'puts "RELAY FROZEN POOL: {len(frames)} snapshots; {len(states)} accepted histories; globally ordered actual s; not continuous MD"\n'
    (bundle / "view_path.vmd").write_text(text)
    full_tcl(
        bundle,
        WORK / "test_neb_us_movie_loading.py",
        WORK / "complete_viewer_fixture.log",
        previous["atoms"],
        len(frames),
    )
    ordering = dict(
        all_frames_redecoded=True,
        corrected_backward_steps=0,
        permutation_bijective=True,
        minimum_s=float(actual_s.min()),
        maximum_s=float(actual_s.max()),
        maximum_CV_difference_from_PMF_dataset_A=delta,
        source_config_sha256=sha(sources_path),
        stable_ties="prior cache order then new native export order",
    )
    sampling_ranges = {}
    for row in frames:
        sampling_ranges.setdefault(row["state_id"], []).append(
            row["production_time_ps"]
        )
    manifest = dict(
        frames=len(frames),
        atoms=previous["atoms"],
        independent_histories=len(states),
        histories=plan["histories"],
        cohort_history_counts=plan["cohort_history_counts"],
        frame_plan=frames,
        discard_once_production_ps=5,
        frozen_PMF_sources_sha256=sha(sources_path),
        frozen_PMF_dataset_sha256=sha(freeze / "dataset.npz"),
        frozen_PMF_selection_sha256=sha(freeze / "selection.json"),
        frozen_PMF_pool_retained_observations=int(data["counts"].sum()),
        sampled_time_ranges_ps={
            k: [min(v), max(v)] for k, v in sampling_ranges.items()
        },
        cached_frames=previous["frames"],
        new_frames=native["frames"],
        coordinate_verification=evidence,
        ordering=ordering,
        camera=previous["camera"],
        actual_headless_VMD=dict(
            run_this_refresh=False,
            reason="VMD unavailable on Violet/BSD; Geranium excluded by PI preference",
        ),
        complete_Tcl_fixture_passed=True,
        graphical_image_rendered=False,
        sampling_converged=False,
        native_jobs_changed=False,
        trajectory_semantics="downsampled accepted physical frames globally sorted by measured s; independent biased histories, not continuous reactive MD",
        prior_verified_bundle=str(old),
        display_policy_version=previous["display_policy_version"],
        publication_utc=datetime.now(timezone.utc).isoformat(),
    )
    manifest["file_sha256"] = {
        name: sha(bundle / name)
        for name in ["path.parm7", "path.dcd", "qm_indices.json", "view_path.vmd"]
    }
    (bundle / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (bundle / "README.md").write_text(
        f"# Relay accepted-pool progress viewer\n\n{len(frames)} snapshots from all {len(states)} eligible histories in the PMF freeze. "
        f"57 original histories accepted through 100 ps; 65 older supplements through 30 ps; 24 new two-coordinate controls through {plan['new_history_horizon_ps']} ps. "
        "The initial 5 ps of production is discarded once per history. The 28 new three-coordinate histories have no eligible production and are excluded.\n\n"
        f"This downsampled movie reuses {previous['frames']} previously verified old-history snapshots and adds {native['frames']} new snapshots, two from each retained 5 ps block. "
        "Cached old-history sample horizons are 100 ps for originals and 15–30 ps for supplements; the exact sampled range for every history is in manifest.json. "
        "It does not claim to show every newly accepted old-supplement block or every PMF observation. Every displayed frame maps to this freeze's dataset row and native source/frame/time. "
        "All frames are globally sorted by measured frozen-reference BGP progress s, with zero backward steps. Independent biased histories do not form continuous reactive MD.\n\n"
        "Open view_path.vmd with matching path.parm7, path.dcd and qm_indices.json. The script resolves its own directory. "
        "Established physical QM mapping, element colors, 0.2-A sticks, hidden chain cartoons, measurements and protein camera are preserved. "
        "The complete Tcl fixture passed; all physical DCD frames, periodic boxes, atom counts and nonzero coordinates were verified. "
        "Native VMD was not run this refresh and no graphical image was rendered.\n"
    )
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(
            f"{sha(p)}  {p.name}\n" for p in sorted(bundle.iterdir()) if p.is_file()
        )
    )
    run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=bundle)
    # Exercise the exact current-movie transfer filters from the maintained pull script.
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
    result = run(
        ["bash", "-c", command],
        env=dict(os.environ, movie_source=str(bundle), movie_destination=str(transfer)),
        capture_output=True,
        text=True,
    )
    (WORK / "actual_pull_filter_test.log").write_text(result.stdout + result.stderr)
    run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=transfer)
    if {p.name for p in transfer.iterdir()} != {p.name for p in bundle.iterdir()}:
        raise ValueError("Standalone pull omitted checksummed files")
    journal(
        "outcome",
        f"Verified {len(frames)} frames/{previous['atoms']} atoms/{len(states)} histories; 0 backward s steps; CV delta {delta:g} A; complete Tcl and real uncapped pull checksums pass; no native VMD this refresh",
    )
    journal(
        "intent",
        f"Publish immutable {publication_name}; atomically update current/latest_verified only after complete payload and standalone verification",
    )
    target = BASE / "vmd_progress" / publication_name
    if target.exists():
        raise FileExistsError(target)
    bundle.rename(target)
    prior = {}
    for name in ["current", "latest_verified"]:
        alias = target.parent / name
        prior[name] = os.readlink(alias)
        pending = alias.with_name("." + name + "_evening_pending")
        pending.symlink_to(target.name)
        os.replace(pending, alias)
    run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=target)
    receipt = dict(
        accepted=True,
        verified_viewer=str(target / "view_path.vmd"),
        viewer=str(target.parent / "current/view_path.vmd"),
        frames=len(frames),
        atoms=previous["atoms"],
        histories=len(states),
        prior_alias_targets=prior,
        manifest_sha256=sha(target / "manifest.json"),
        checksum_file_sha256=sha(target / "SHA256SUMS.txt"),
    )
    (WORK / "publication_acceptance.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )
    journal(
        "outcome",
        f"Published {target}; manifest {receipt['manifest_sha256']}; all checksums valid; previous generations preserved",
    )
