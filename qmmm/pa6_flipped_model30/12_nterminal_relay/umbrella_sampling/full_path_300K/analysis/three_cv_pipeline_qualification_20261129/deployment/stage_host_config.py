"""Stage explicitly qualified host metadata without changing MD inputs."""

import argparse
import json
import logging
from pathlib import Path

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_joint_portability import retarget_prepared

LOGGER = logging.getLogger(__name__)
ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = Path(__file__).resolve().parents[1]


def main() -> None:
    """Write one new immutable host configuration and explicit label assignment."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("host", choices=("verbena", "azalea", "bsd-a100"))
    args = parser.parse_args()
    host = args.host
    canonical = BASE / "preparation/joint_controls/prepared.json"
    cfg = json.loads(canonical.read_text())
    queue = json.loads((BASE / "preparation/queue.json").read_text())["labels"]
    azalea = [
        "activation_04_Nalpha",
        "activation_07_OG1",
        "bridge_04_Nalpha",
        "bridge_07_OG1",
    ]
    remaining = [label for label in queue if label not in azalea]
    labels = {"verbena": remaining[:16], "azalea": azalea, "bsd-a100": remaining[16:]}
    assert list(map(len, labels.values())) == [16, 4, 8]
    assert len(set(sum(labels.values(), []))) == len(queue) == 28
    remote_root = Path("/data/jpc/projects/covalent-enzyme-design")
    if host == "verbena":
        gate = BASE / "runtime/crosshost_acceptance.json"
        assert json.loads(gate.read_text())["passed"] is True
        runtime = cfg["targets_plan"]["runtime_sha256"]
        engine = cfg["targets_plan"]["sander"]
        environment = cfg["targets_plan"]["environment"]
    else:
        dirname = "runtime_azalea" if host == "azalea" else "runtime_bsd_a100"
        pins = json.loads((BASE / dirname / "production_runtime_pins.json").read_text())
        assert pins["native_qualified"] is True
        runtime = pins["native_runtime_sha256"]
        engine = pins["native_engine"]
        environment = {**cfg["targets_plan"]["environment"], **pins["environment"]}
        remote_root = Path(pins["project_root"])
        gate = BASE / dirname / "acceptance.json"
        assert json.loads(gate.read_text())["qualified"] is True
    native_engine = engine
    if host == "bsd-a100":
        guard = BASE / "deployment/sander_disk_guard.sh"
        engine = str(remote_root / guard.relative_to(ROOT))
        runtime[engine] = digest(guard)
        environment.update(
            NYL12_NATIVE_ENGINE=native_engine,
            NYL12_FREE_RESERVE_BYTES=str(15 * 1024**3),
        )
    destination = BASE / "deployment" / host / "prepared.json"
    frozen = json.loads((BASE / "deployment/source_manifest.json").read_text())
    retarget_prepared(canonical, destination, ROOT, remote_root, frozen)
    deployed = json.loads(destination.read_text())
    old_runtime = deployed["targets_plan"]["runtime_sha256"]
    for name in old_runtime:
        del deployed["external_files_sha256"][name]
    deployed["external_files_sha256"].update(runtime)
    deployed["targets_plan"].update(
        sander=engine, environment=environment, runtime_sha256=runtime
    )
    deployed["deployment_provenance"].update(
        host=host,
        assigned_labels=labels[host],
        native_equivalence_receipt=str(gate),
        native_equivalence_sha256=digest(gate),
        native_payload_bytes_changed=False,
    )
    plan = destination.with_name("deployment_plan.json")
    write_json(plan, deployed["targets_plan"])
    deployed["target_plan_sha256"] = digest(plan)
    write_json(destination, deployed)
    destination.with_suffix(".sha256").write_text(digest(destination) + "\n")
    write_json(
        destination.with_name("assignment.json"),
        {
            "host": host,
            "labels": labels[host],
            "all_assignments": labels,
            "remote_root": str(remote_root),
            "remote_prepared": str(remote_root / canonical.relative_to(ROOT)),
            "remote_source": str(
                remote_root / (BASE / "deployment/source_snapshot").relative_to(ROOT)
            ),
            "sha256": digest(destination),
            "native_gate": str(gate),
            **(
                {"cpu_by_label": dict(zip(labels[host], range(2, 10), strict=True))}
                if host == "bsd-a100"
                else {}
            ),
        },
    )
    LOGGER.info("Staged %s: %d simultaneous histories", host, len(labels[host]))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
