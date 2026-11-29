"""Collect native accepted snapshots and publish an immutable all122 VMD bundle."""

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
import time
import numpy as np
from parmed.amber import AmberParm
from nyl12_covalent.neb_us_movie_vmd import render_movie_vmd
from nyl12_covalent.path_inspection import dcd_counts
from movie_checks import compatible_camera, concatenate, full_tcl, sha

ROOT = Path("/data/jpc/covalent-enzyme-design")
WORK = Path(__file__).resolve().parent
BASE = WORK.parent.parent
SSH = ["ssh", "-i", "/home/jpc/.ssh/id_ed25519_aster", "-o", "BatchMode=yes"]


def run(args: list[str], **kwargs: object) -> subprocess.CompletedProcess:
    """Execute an exact argument vector and fail without a fallback."""
    return subprocess.run(args, check=True, **kwargs)


def journal(phase: str, action: str) -> None:
    """Append reproducible finalizer actions and rollback guidance."""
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
            "Same-pool all122history movie refresh while US continues",
            "--rollback",
            "Retain new generation; restore prior stable symlink target from publication_acceptance.json",
        ]
    )


def collect() -> dict:
    """Wait for native export completion and collect only complete curated files."""
    deadline = time.monotonic() + 7200
    results = {}
    while len(results) < 3:
        for host in ["azalea", "violet", "geranium"]:
            if host in results:
                continue
            path = WORK / f"job_{host}/status.json"
            status = json.loads(
                path.read_text()
                if host == "violet"
                else subprocess.check_output(
                    SSH + [host, shlex.join(["cat", str(path)])]
                )
            )
            if status.get("ended_utc"):
                if status["exit_status"] != 0:
                    raise RuntimeError("Native snapshot export failed: " + host)
                if host != "violet":
                    target = WORK / f"export_{host}"
                    target.mkdir(exist_ok=True)
                    run(
                        [
                            "rsync",
                            "-a",
                            "-e",
                            shlex.join(SSH),
                            f"{host}:{WORK}/export_{host}/part.dcd",
                            f"{host}:{WORK}/export_{host}/manifest.json",
                            str(target) + "/",
                        ]
                    )
                    run(
                        [
                            "rsync",
                            "-a",
                            "-e",
                            shlex.join(SSH),
                            f"{host}:{WORK}/job_{host}/",
                            str(WORK / f"collected_job_{host}") + "/",
                        ]
                    )
                results[host] = status
        if time.monotonic() > deadline:
            raise TimeoutError("Native snapshot export exceeded two hour bound")
        if len(results) < 3:
            time.sleep(45)
    return results


def headless(bundle: Path, frames: int, atoms: int) -> dict:
    """Load the actual complete bundle with the existing Geranium VMD binary."""
    remote = WORK / "headless_bundle_attempt02"
    run(SSH + ["geranium", shlex.join(["mkdir", str(remote)])])
    run(
        ["rsync", "-a", "-e", shlex.join(SSH), str(bundle) + "/", f"geranium:{remote}/"]
    )
    script = WORK / "headless_verify.tcl"
    script.write_text(
        "if {[catch {source {"
        + str(remote / "view_path.vmd")
        + '}} problem]} {puts stderr "ALL_HISTORY_SCENE_FAILED: $problem"; exit 1}\n'
        + f"if {{[molinfo top get numframes] != {frames} || [molinfo top get numatoms] != {atoms}}} {{error {{Scene dimensions differ}}}}\n"
        + "puts ALL_HISTORY_SCENE_OK\nquit\n"
    )
    run(["rsync", "-a", "-e", shlex.join(SSH), str(script), f"geranium:{WORK}/"])
    result = run(
        SSH
        + [
            "geranium",
            shlex.join(
                [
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
            ),
        ],
        capture_output=True,
        text=True,
        timeout=300,
    )
    (WORK / "headless_VMD.log").write_text(result.stdout + result.stderr)
    if (
        "ALL_HISTORY_SCENE_OK" not in result.stdout
        or "NYL12 DISPLAY OK" not in result.stdout
        or "FAILED" in result.stdout + result.stderr
    ):
        raise ValueError(
            "Actual complete VMD scene failed; inspect retained headless log"
        )
    return dict(
        host="geranium",
        binary="/usr/local/bin/vmd",
        complete_scene_loaded=True,
        frames=frames,
        atoms=atoms,
        graphical_image_rendered=False,
        log_sha256=sha(WORK / "headless_VMD.log"),
    )


def main() -> None:
    """Assemble, validate and atomically promote the frozen all-cohort movie."""
    journal(
        "intent",
        "Wait for strict native exports then collect curated source-verified frames",
    )
    statuses = collect()
    journal(
        "outcome",
        "All three native export processes completed successfully; curated DCDs and receipts collected",
    )
    journal(
        "intent",
        "Assemble frozen pool frame order, render Tcl8.5-compatible scene and verify every native frame plus complete actual VMD loading",
    )
    plan = json.loads((WORK / "plan.json").read_text())
    if sha(WORK / "frozen_sources.json") != plan["frozen_sources_sha256"]:
        raise ValueError("Frozen PMF sources changed")
    reference = json.loads((WORK / "reference_manifest.json").read_text())
    manifests = {
        host: json.loads((WORK / f"export_{host}/manifest.json").read_text())
        for host in statuses
    }
    for host, manifest in manifests.items():
        if (
            sha(WORK / f"export_{host}/part.dcd") != manifest["trajectory_sha256"]
            or manifest["frozen_sources_sha256"] != plan["frozen_sources_sha256"]
        ):
            raise ValueError("Transferred native export identity differs")
    lookup = {
        (row["state_id"], row["path"], row["source_frame1based"]): dict(row, host=host)
        for host, m in manifests.items()
        for row in m["frame_plan"]
    }
    frames = []
    for block in plan["blocks"]:
        for index in [50, 100]:
            row = lookup[(block["state_id"], block["path"], index)]
            frames.append(dict(row, output_frame0based=len(frames)))
    if (
        len(frames) != plan["expected_frames"]
        or len({r["state_id"] for r in frames}) != 122
    ):
        raise ValueError("Incomplete frozen122 movie frame plan")
    bundle = WORK / "publication_pending"
    bundle.mkdir()
    shutil.copy2(WORK / "reference.parm7", bundle / "path.parm7")
    atoms = len(AmberParm(str(bundle / "path.parm7")).atoms)
    evidence = concatenate(
        {host: WORK / f"export_{host}/part.dcd" for host in manifests},
        frames,
        bundle / "path.dcd",
        atoms,
    )
    if dcd_counts(bundle / "path.dcd") != (len(frames), atoms):
        raise ValueError("Assembled native DCD dimensions differ")
    # First native sampled frame provides the single fixed protein camera.
    probe = WORK / "first_frame.in"
    probe.write_text(
        f"parm {bundle}/path.parm7\ntrajin {bundle}/path.dcd 1 1\ntrajout {WORK}/first_frame.pdb pdb\nrun\nquit\n"
    )
    result = run(
        ["/data/jpc/code/ambertools26/venv/bin/cpptraj", "-i", str(probe)],
        capture_output=True,
        text=True,
    )
    (WORK / "first_frame.log").write_text(result.stdout + result.stderr)
    xyz = np.array(
        [
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            for line in (WORK / "first_frame.pdb").read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
    )
    if xyz.shape != (atoms, 3):
        raise ValueError("Independent cpptraj coordinate probe failed")
    if sha(Path(plan["topology"])) != plan["native_topology_sha256"]:
        raise ValueError("Native source topology changed")
    text = render_movie_vmd(
        AmberParm(plan["topology"]),
        reference["original_atom_ids_1based"],
        reference["qm_atom_ids_1based"],
        reference["display_roles_1based"],
        len(frames),
    )
    from parmed.periodic_table import Element

    native = AmberParm(plan["topology"])
    elements = [
        Element[native.atoms[i - 1].atomic_number]
        for i in reference["original_atom_ids_1based"]
    ]
    if any(symbol not in {"C", "H", "N", "O", "S", "P"} for symbol in elements):
        raise ValueError("Undeclared physical element in verified source topology")
    element_tcl = (
        "set physical_elements [atomselect $molid all]; $physical_elements set element {"
        + " ".join(elements)
        + "}; $physical_elements delete\n"
    )
    text = text.replace(
        "molinfo $molid set frame 0\n", element_tcl + "molinfo $molid set frame 0\n", 1
    )
    text, camera = compatible_camera(text, xyz, reference)
    text += '\nputs "RELAY ALL122: 57main plus65supplement histories;2704source snapshots;initial5psdiscarded;biased histories are not continuous MD"\n'
    (bundle / "view_path.vmd").write_text(text)
    mapping = {
        old: new for new, old in enumerate(reference["original_atom_ids_1based"])
    }
    (bundle / "qm_indices.json").write_text(
        json.dumps(
            dict(
                original_qm_atom_ids_1based=reference["qm_atom_ids_1based"],
                stripped_qm_atom_indices_0based=[
                    mapping[i] for i in reference["qm_atom_ids_1based"]
                ],
                original_to_stripped_index_0based=mapping,
                roles_1based=reference["display_roles_1based"],
            ),
            indent=2,
        )
        + "\n"
    )
    full_tcl(
        bundle,
        WORK / "test_neb_us_movie_loading.py",
        WORK / "complete_viewer_fixture.log",
        atoms,
        len(frames),
    )
    actual = headless(bundle, len(frames), atoms)
    manifest = dict(
        frames=len(frames),
        atoms=atoms,
        independent_histories=122,
        cohort_history_counts=dict(Counter(r["group"] for r in plan["histories"])),
        histories=plan["histories"],
        frame_plan=frames,
        discard_once_production_ps=5,
        frames_per_retained_block=2,
        frozen_PMF_sources_sha256=plan["frozen_sources_sha256"],
        frozen_selection_sha256=plan["frozen_selection_sha256"],
        coordinate_verification=evidence,
        camera=camera,
        actual_headless_VMD=actual,
        graphical_image_rendered=False,
        sampling_converged=False,
        trajectory_semantics=evidence["trajectory_semantics"],
        display_policy_version="20261126-typeprefix3",
        Tcl_compatibility="8.5 catch; try8.6 removed; actual VMD scene loaded",
        publication_utc=datetime.now(timezone.utc).isoformat(),
        native_jobs_changed=False,
        old_VMD_element_metadata="Explicit elements from verified native Amber atomic numbers assigned in VMD memory; original files unchanged",
        native_host_verification={
            host: {
                k: m[k]
                for k in [
                    "coordinate_verification",
                    "cell_repair",
                    "trajectory_sha256",
                    "exporter_sha256",
                    "plan_sha256",
                ]
            }
            for host, m in manifests.items()
        },
    )
    manifest["file_sha256"] = {
        name: sha(bundle / name)
        for name in ["path.parm7", "path.dcd", "view_path.vmd", "qm_indices.json"]
    }
    (bundle / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (bundle / "README.md").write_text(
        "# All122 accepted relay umbrella histories\n\n57main +65supplement histories from the same frozen PMF pool. Two snapshots from every retained accepted5psblock,2704frames total. Initial5ps discarded once per history. All seven cohorts are included; histories/window ordering does not form a continuous MD trajectory. Full source/frame/native-time/production-time/receipt provenance and perhistory horizons are recorded in manifest.json.\n\nOpen view_path.vmd with matching path.parm7,path.dcd,qm_indices.json. Actual complete scene loaded in Geranium VMD text mode; no graphical image was rendered. Protein-based camera is fixed from the first frame; no coordinates transformed.\n"
    )
    files = sorted(p for p in bundle.iterdir() if p.is_file())
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(f"{sha(p)}  {p.name}\n" for p in files)
    )
    run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=bundle)
    journal(
        "outcome",
        "All2704 source frames accepted;122histories;complete Tcl fixture and actual Geranium VMD scene passed;portable checksums verified",
    )
    journal(
        "intent",
        "Promote immutable verified_all122_20261129_001 and atomically update current/latest_verified symlinks preserving previous generation",
    )
    target = BASE / "vmd_progress/verified_all122_20261129_001"
    if target.exists():
        raise FileExistsError(target)
    bundle.rename(target)
    prior = {}
    for name in ["current", "latest_verified"]:
        alias = BASE / "vmd_progress" / name
        if not alias.is_symlink():
            raise ValueError("Expected existing stable symlink: " + str(alias))
        prior[name] = os.readlink(alias)
        temporary = alias.with_name("." + name + "_all122_pending")
        os.symlink(target.name, temporary)
        os.replace(temporary, alias)
        run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=alias)
    receipt = dict(
        accepted=True,
        viewer=str(BASE / "vmd_progress/current/view_path.vmd"),
        verified_viewer=str(target / "view_path.vmd"),
        frames=len(frames),
        histories=122,
        prior_alias_targets=prior,
        manifest_sha256=sha(target / "manifest.json"),
        checksum_file_sha256=sha(target / "SHA256SUMS.txt"),
        headless_VMD=actual,
        native_export_process_status=statuses,
    )
    (WORK / "publication_acceptance.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )
    journal(
        "outcome",
        "Published immutable all122 complete movie;bothstablealiases resolve verified_all122_20261129_001 and their final checksums pass",
    )
    logging.info("Published %s", receipt["viewer"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
