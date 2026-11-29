"""Correct all122 movie ordering using actual per-frame frozen-PMF progress."""

from __future__ import annotations
from collections import Counter
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import numpy as np
from movie_checks import concatenate, full_tcl, sha
from ordering import decoded_features, projected_s, stable_order

ROOT = Path("/data/jpc/covalent-enzyme-design")
WORK = Path(__file__).resolve().parent
BASE = WORK.parent.parent
OLD = BASE / "vmd_progress/verified_all122_20261129_001"
PMF = BASE / "analysis/refresh_20261129"
SSH = ["ssh", "-i", "/home/jpc/.ssh/id_ed25519_aster", "-o", "BatchMode=yes"]


def run(args: list[str], **kwargs: object) -> subprocess.CompletedProcess:
    """Execute explicit arguments with no silent fallback."""
    return subprocess.run(args, check=True, **kwargs)


def journal(phase: str, action: str) -> None:
    """Record exact correction steps and rollback guidance."""
    run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "relay_movie_refresh",
            "--phase",
            phase,
            "--permission-mode",
            "escalated",
            "--action",
            action,
            "--reason",
            "PIrequested actual per-frame global s ordering; no newframes or scientific calculations",
            "--rollback",
            "Restore current/latest_verified toverified_all122_20261129_001;preservebothgenerations",
        ]
    )


def actual_vmd(bundle: Path) -> dict:
    """Verify the full corrected scene with CPU-only single-thread native VMD."""
    remote = WORK / "headless_bundle"
    run(SSH + ["geranium", shlex.join(["mkdir", "-p", str(remote)])])
    run(
        ["rsync", "-a", "-e", shlex.join(SSH), str(bundle) + "/", f"geranium:{remote}/"]
    )
    script = WORK / "headless_verify.tcl"
    script.write_text(
        "if {[catch {source {"
        + str(remote / "view_path.vmd")
        + '}} problem]} {puts stderr "SORDER_SCENE_FAILED: $problem";exit 1}\n'
        + "if {[molinfo top get numframes] !=2704 || [molinfo top get numatoms] !=19967} {error {Sordered scene dimensions differ}}\nputs SORDER_SCENE_OK\nquit\n"
    )
    run(["rsync", "-a", "-e", shlex.join(SSH), str(script), f"geranium:{WORK}/"])
    args = [
        "env",
        "VMDNOCUDA=1",
        "VMDFORCECPUCOUNT=1",
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "CUDA_VISIBLE_DEVICES=",
        "/usr/bin/nice",
        "-n",
        "19",
        "/usr/bin/ionice",
        "-c",
        "3",
        "/usr/local/bin/vmd",
        "-dispdev",
        "text",
        "-e",
        str(script),
    ]
    result = run(
        SSH + ["geranium", shlex.join(args)],
        capture_output=True,
        text=True,
        timeout=300,
    )
    log = result.stdout + result.stderr
    (WORK / "headless_VMD.log").write_text(log)
    if (
        "SORDER_SCENE_OK" not in log
        or "NYL12 DISPLAY OK" not in log
        or "CUDA support disabled" not in log
        or "1 CPU detected" not in log
        or "FAILED" in log
    ):
        raise ValueError("CPU-only actual VMD scene gate failed")
    return dict(
        complete_scene_loaded=True,
        host="geranium",
        CPUs=1,
        CUDA_disabled=True,
        graphical_image_rendered=False,
        log_sha256=sha(WORK / "headless_VMD.log"),
    )


def main() -> None:
    """Reorder exact existing frames and publish only after strict axis acceptance."""
    journal(
        "intent",
        "Decode all2704currentphysicalframes;bind frozen PMF rows;compute actual s and stable global permutation",
    )
    request = json.loads((PMF / "analysis_request.json").read_text())
    if (
        sha(PMF / "dataset.npz") != request["dataset_sha256"]
        or sha(PMF / "sources.json") != request["sources_sha256"]
    ):
        raise ValueError("Frozen PMF input hash changed")
    source = json.loads((PMF / "sources.json").read_text())
    old = json.loads((OLD / "manifest.json").read_text())
    if old["frozen_PMF_sources_sha256"] != request["sources_sha256"]:
        raise ValueError("Existing movie differs from frozen PMF source pool")
    for name, digest in old["file_sha256"].items():
        if sha(OLD / name) != digest:
            raise ValueError("Existing immutable001 payload identity changed")
    reference = json.loads((WORK / "reference_manifest.json").read_text())
    q = decoded_features(OLD / "path.dcd", reference["original_atom_ids_1based"])
    s = projected_s(q, request["config"])
    data = np.load(PMF / "dataset.npz")
    counts = data["counts"]
    offsets = np.r_[0, np.cumsum(counts)]
    state_index = {
        state["state_id"]: index for index, state in enumerate(source["states"])
    }
    rows = []
    for frame in old["frame_plan"]:
        index = state_index[frame["state_id"]]
        local = round((frame["production_time_ps"] - 5) / 0.05) - 1
        if (
            not 0 <= local < counts[index]
            or counts[index] != source["states"][index]["retained_frames"]
        ):
            raise ValueError("Existing source frame does not map to retained PMF row")
        rows.append(int(offsets[index] + local))
    expected_q = data["q"][rows]
    delta = float(np.max(np.abs(q - expected_q)))
    if delta > 5e-5:
        raise ValueError(f"Decoded CVs differ from frozen PMF source rows: {delta}")
    dataset_s = projected_s(expected_q, request["config"])
    order = stable_order(s)
    frames = []
    for new_index, old_index in enumerate(order.tolist()):
        row = dict(old["frame_plan"][old_index])
        row["prior_movie_frame0based"] = old_index
        row["source_export_frame0based"] = row["local_frame0based"]
        row["local_frame0based"] = old_index
        row["output_frame0based"] = new_index
        row["actual_projected_s"] = float(s[old_index])
        row["decoded_q_acyl_q_act_q_del_A"] = q[old_index].tolist()
        row["frozen_PMF_dataset_row0based"] = rows[old_index]
        row["frozen_PMF_projected_s"] = float(dataset_s[old_index])
        frames.append(row)
    (WORK / "actual_s_original_order.json").write_text(
        json.dumps(
            dict(
                s=s.tolist(),
                permutation0based=order.tolist(),
                frozen_dataset_rows0based=rows,
            ),
            indent=2,
        )
        + "\n"
    )
    journal(
        "outcome",
        f"Boundall2704snapshots to135200rowfrozenPMFdataset;maximumCVdifference{delta:g}A;stableactualspermutationready",
    )
    journal(
        "intent",
        "Reorder exact DCDframebytes;independentlydecodeeverynewframe;requirestrictnondecreasingsandbijective2704frameidentity",
    )
    bundle = WORK / "publication_pending"
    bundle.mkdir()
    for name in ["path.parm7", "qm_indices.json"]:
        shutil.copy2(OLD / name, bundle / name)
    evidence = concatenate(
        {host: OLD / "path.dcd" for host in ["azalea", "violet", "geranium"]},
        frames,
        bundle / "path.dcd",
        old["atoms"],
    )
    decoded = decoded_features(
        bundle / "path.dcd", reference["original_atom_ids_1based"]
    )
    verified_s = projected_s(decoded, request["config"])
    stored = np.array([row["actual_projected_s"] for row in frames])
    if (
        not np.array_equal(decoded, q[order])
        or not np.array_equal(verified_s, stored)
        or np.any(np.diff(verified_s) < 0)
    ):
        raise ValueError("Every-frame decodedactuals order verification failed")
    if len({row["prior_movie_frame0based"] for row in frames}) != 2704 or Counter(
        row["group"] for row in frames
    ) != Counter(row["group"] for row in old["frame_plan"]):
        raise ValueError("Snapshot set or supplemental cohort inclusion changed")
    text = (OLD / "view_path.vmd").read_text()
    text = text.replace(
        "set title {N-terminal relay umbrella sampling}",
        "set title {Relay all122: globally ordered actual s}",
    )
    text += '\nputs "SORDER VERIFIED: 2704samephysicalsnapshots;122histories;globalstableactual-PMF-sorder;notcontinuousMD"\n'
    (bundle / "view_path.vmd").write_text(text)
    full_tcl(
        bundle,
        WORK / "test_neb_us_movie_loading.py",
        WORK / "complete_viewer_fixture.log",
        old["atoms"],
        old["frames"],
    )
    headless = actual_vmd(bundle)
    ordering = dict(
        key="actualperframe decodedphysicalq→frozenPMFhardproject_path.s;equalAngstrom;unchangedreferencepolyline",
        stable_ties="original001movieframeindex",
        all_frames_redecoded=True,
        strict_nonnegative_s_differences=True,
        exact_stored_s_recomputation=True,
        minimum_s=float(verified_s.min()),
        maximum_s=float(verified_s.max()),
        minimum_adjacent_delta_s=float(np.diff(verified_s).min()),
        maximum_adjacent_delta_s=float(np.diff(verified_s).max()),
        original_backward_steps=int(np.sum(np.diff(s) < 0)),
        corrected_backward_steps=0,
        permutation_bijective=True,
        old_movie_generation=OLD.name,
        frozen_dataset_sha256=request["dataset_sha256"],
        frozen_request_sha256=sha(PMF / "analysis_request.json"),
        maximum_CV_difference_from_PMF_dataset_A=delta,
        maximum_s_difference_from_PMF_dataset=float(np.max(np.abs(s - dataset_s))),
        coordinate_box_frame_records_unchanged=True,
    )
    old.update(
        frame_plan=frames,
        ordering=ordering,
        coordinate_verification=evidence,
        actual_headless_VMD=headless,
        trajectory_semantics="same native snapshots globally stable sorted by actual projected s;notcontinuousMD",
        publication_utc=datetime.now(timezone.utc).isoformat(),
    )
    old["file_sha256"] = {
        name: sha(bundle / name)
        for name in ["path.parm7", "path.dcd", "view_path.vmd", "qm_indices.json"]
    }
    (bundle / "manifest.json").write_text(json.dumps(old, indent=2) + "\n")
    (bundle / "README.md").write_text(
        "# Relay all122 movie: actual per-frame s order\n\nExactly the same2704native snapshots from122histories as generation001,now globally stable sorted by actual projected s recomputed from each decoded physical DCDframe. Every new frame was redecoded and its stored s recomputed identically; no negative adjacent s differences remain. All coordinates and periodic boxes are byte-identical under a bijective permutation. Equal-s ties retain oldframeorder.\n\n57main and65supplement histories remain included;initial5psdiscard unchanged. This ordering assembles a structural progress movie,not continuous reactive MD. Full old/newframeindex,native source,time,PMFdatasetrow,CVs and actuals are embedded in manifest.json. Styling and fixedprotein camera preserved;actualCPU-onlyVMD scene verified.\n"
    )
    files = sorted(p for p in bundle.iterdir() if p.is_file())
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(f"{sha(p)}  {p.name}\n" for p in files)
    )
    run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=bundle)
    (WORK / "ordering_acceptance.json").write_text(
        json.dumps(ordering, indent=2) + "\n"
    )
    journal(
        "outcome",
        f"Acceptedstrictglobalactualsorder{verified_s[0]:.12g}to{verified_s[-1]:.12g};all2704decodedframesexact;0backwardsteps;actualCPU-onlyVMDpassed",
    )
    journal(
        "intent",
        "Publishverified_all122_sordered_20261129_002 andatomicallyupdatecurrent/latest_verified;preserve001",
    )
    target = BASE / "vmd_progress/verified_all122_sordered_20261129_002"
    if target.exists():
        raise FileExistsError(target)
    bundle.rename(target)
    prior = {}
    for name in ["current", "latest_verified"]:
        alias = BASE / "vmd_progress" / name
        prior[name] = os.readlink(alias)
        temporary = alias.with_name("." + name + "_sordered_pending")
        os.symlink(target.name, temporary)
        os.replace(temporary, alias)
        run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=alias)
    receipt = dict(
        accepted=True,
        viewer=str(BASE / "vmd_progress/current/view_path.vmd"),
        verified_viewer=str(target / "view_path.vmd"),
        frames=2704,
        histories=122,
        supplement_histories=65,
        ordering=ordering,
        prior_alias_targets=prior,
        manifest_sha256=sha(target / "manifest.json"),
        checksum_file_sha256=sha(target / "SHA256SUMS.txt"),
    )
    (WORK / "publication_acceptance.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )
    journal(
        "outcome",
        "Publishedactualsordered002;bothstablealiasespoint002andfinalchecksumsverified;001retainedunchanged",
    )
    logging.info("Published actual-s ordered viewer: %s", receipt["viewer"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
