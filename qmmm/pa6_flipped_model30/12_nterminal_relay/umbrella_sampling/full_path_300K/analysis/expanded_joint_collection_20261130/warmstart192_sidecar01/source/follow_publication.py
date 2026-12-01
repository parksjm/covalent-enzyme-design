"""Publish and return only exact192, parity-qualified complete200 sidecar CIs."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
import time
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT.parent / "release03"
REPO = Path("/data/jpc/covalent-enzyme-design")
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "IdentitiesOnly=yes", "azalea"]
FILES = ["conditional_ci.json", "canary_acceptance.json", "acceptance.json"]


def digest(path: Path) -> str:
    """Hash one explicitly selected artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, data: Any) -> None:
    """Atomically render native JSON with explicit unsupported values."""
    temporary = path.with_suffix(path.suffix + ".next")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def journal(phase: str, action: str) -> None:
    """Record bounded publication transitions in the active append-only journal."""
    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts/record_agent_action.py"),
            "--log",
            str(REPO / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "ci192_publication_follower",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized unattended exact192 matched200 CI publication",
            "--rollback",
            "New immutable publication; original jobs and figures preserved",
        ],
        check=True,
    )


def publish_remote() -> None:
    """Require all scientific parity gates before rendering the exact matched pool."""
    sys.path.insert(0, str(BASE))
    from runtime import verify
    from recovery_plot import plot_report
    from nyl12_covalent.relay_pooled_estimator import make_projections
    import numpy as np

    verify()
    for name, expected in json.loads(
        (BASE / "ci_data_sources.json").read_text()
    ).items():
        if digest(BASE / "ci_data" / name) != expected:
            raise ValueError("Frozen192 source changed")
    results = ROOT / "results"
    accepted = json.loads((results / "acceptance.json").read_text())
    canary = json.loads((results / "canary_acceptance.json").read_text())
    if not accepted["process_complete"] or not canary["accepted"]:
        raise ValueError("Missing completed200/parity acceptance")
    if (accepted["states"], accepted["frames"], accepted["replicates"]) != (
        192,
        158400,
        200,
    ):
        raise ValueError("Wrong CI dataset")
    intervals = json.loads((results / "conditional_ci.json").read_text())
    if any(
        v["disconnected_replicates"] != 0 or len(v["replicates_pmf"]) != 200
        for v in intervals.values()
    ):
        raise ValueError("Disconnected/incomplete exact200 refits")
    for index, expected in accepted["replicate_sha256"].items():
        if (
            digest(results / "replicates" / f"replicate_{int(index):03d}.npz")
            != expected
        ):
            raise ValueError("Completed refit changed")
    original = json.loads((BASE / "ci_results/canary_acceptance.json").read_text())
    if not (
        accepted["exact200_indices_sha256"]
        == canary["exact200_indices_sha256"]
        == original["fixed200_draw_indices_sha256"]
    ):
        raise ValueError("200 fixed draw indices differ")
    sources = json.loads((BASE / "ci_data/canonical_sources.json").read_text())
    report = json.loads((BASE / "ci_data/point.json").read_text())
    if (report["states"], report["frames"]) != (192, 158400):
        raise ValueError("Wrong point dataset")
    with np.load(BASE / "ci_data/pool.npz") as pool:
        definitions = make_projections(pool["q"], sources["config"])
    publication = ROOT / "publication01"
    publication.mkdir(exist_ok=False)
    report.update(
        supplemental_horizon_ps="exact192 matchedsource",
        CI_status="Conditional200refit",
    )
    plot_report(report, definitions, publication, intervals=intervals)
    write(publication / "point.json", report)
    for name in FILES:
        (publication / name).write_bytes((results / name).read_bytes())
    write(
        publication / "source_receipt.json",
        dict(
            states=192,
            frames=158400,
            replicates=200,
            renderer_path=str(BASE / "recovery_plot.py"),
            renderer_sha256=digest(BASE / "recovery_plot.py"),
            source_pins_sha256=digest(BASE / "source_pins.json"),
            sidecar_source_manifest_sha256=digest(ROOT / "source_manifest.json"),
            exact200_indices_sha256=accepted["exact200_indices_sha256"],
            pool_source_sha256=json.loads((BASE / "ci_data_sources.json").read_text()),
            sampling_converged=False,
            scientific_acceptance=False,
            interpretation="Pointwise conditional uncertainty; no physical barrier claim",
        ),
    )
    write(
        publication / "manifest.json",
        {f.name: digest(f) for f in publication.iterdir() if f.is_file()},
    )


def command(argv: list[str]) -> str:
    """Retain exact transport commands, outputs and failures."""
    result = subprocess.run(argv, text=True, capture_output=True, timeout=180)
    with (ROOT / "publication_transport.jsonl").open("a") as stream:
        stream.write(
            json.dumps(
                dict(
                    command=argv,
                    returncode=result.returncode,
                    stdout=result.stdout,
                    stderr=result.stderr,
                )
            )
            + "\n"
        )
    result.check_returncode()
    return result.stdout


def follow() -> None:
    """Wait finitely, publish once, return manifest-listed files and index the result."""
    journal(
        "intent",
        "Wait max7h for exact192 sidecar200; strict parity/disconnected gates, frozenrenderer, manifest-only hashverified return; commands retained publication_transport.jsonl",
    )
    probe = (
        "import json,sys; from pathlib import Path; p=Path(sys.argv[1]); "
        "print(json.dumps({n:json.loads((p/n).read_text()) for n in "
        "('acceptance.json','failure.json') if (p/n).exists()}))"
    )
    started = time.monotonic()
    while time.monotonic() - started < 7 * 3600:
        state = json.loads(
            command([*SSH, shlex.join(["python3", "-c", probe, str(ROOT / "results")])])
        )
        write(
            ROOT / "publication_state.json",
            dict(phase="waiting_accepted200", native=state),
        )
        if "failure.json" in state:
            raise RuntimeError("Sidecar failed: " + json.dumps(state["failure.json"]))
        if state.get("acceptance.json", {}).get("process_complete"):
            break
        time.sleep(90)
    else:
        raise TimeoutError("Unattended publication wait exceeded7h")
    argv = [
        "env",
        "PYTHONPATH=" + str(BASE / "source/src"),
        "OPENBLAS_NUM_THREADS=1",
        "OMP_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "/data/jpc/projects/covalent-enzyme-design/.venv/bin/python",
        "-B",
        str(Path(__file__).resolve()),
        "--publish-remote",
    ]
    command([*SSH, shlex.join(argv)])
    remote = ROOT / "publication01"
    local = ROOT / "returned_publication01"
    local.mkdir(exist_ok=False)
    scp = ["scp", "-q", "-o", "BatchMode=yes", "-o", "IdentitiesOnly=yes"]
    command(
        [*scp, "azalea:" + str(remote / "manifest.json"), str(local / "manifest.json")]
    )
    manifest = json.loads((local / "manifest.json").read_text())
    for name, expected in manifest.items():
        if Path(name).name != name:
            raise ValueError("Nonlocal manifest path")
        command([*scp, "azalea:" + str(remote / name), str(local / name)])
        if digest(local / name) != expected:
            raise ValueError("Returned publication hash differs: " + name)
    latest = dict(
        status="complete_hashverified",
        publication=str(local),
        plot=str(local / "pooled_conditional_CI.png"),
        manifest=str(local / "manifest.json"),
        manifest_sha256=digest(local / "manifest.json"),
        states=192,
        frames=158400,
        replicates=200,
        sampling_converged=False,
        scientific_acceptance=False,
    )
    write(ROOT / "publication_latest.json", latest)
    write(ROOT / "publication_state.json", latest)
    journal(
        "outcome",
        "Exact192 matched200 CI rendered with frozenrenderer and manifestreturned/hashverified: "
        + json.dumps(latest),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--publish-remote", action="store_true")
    args = parser.parse_args()
    if args.publish_remote:
        publish_remote()
    else:
        try:
            follow()
        except Exception as error:
            write(
                ROOT / "publication_failure.json",
                dict(error_type=type(error).__name__, error=str(error)),
            )
            journal(
                "outcome",
                f"Publication failed explicitly: {type(error).__name__}: {error}",
            )
            raise
