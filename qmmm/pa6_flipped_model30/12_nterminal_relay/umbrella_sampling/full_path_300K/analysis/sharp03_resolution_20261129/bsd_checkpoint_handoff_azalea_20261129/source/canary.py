"""Run one excluded 0.05ps Azalea compatibility check from exact BSD checkpoint."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from handoff_prefix import validate_prefix
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_targeted import verify_target
from nyl12_covalent.relay_umbrella_runtime import native_acceptance


def main() -> None:
    """Keep canary process and scientific acceptance separate from production."""
    base = Path(__file__).resolve().parents[1]
    prepared = base / "prepared.json"
    cfg = verify_target(prepared, prepared.with_suffix(".sha256").read_text().strip())
    row = next(w for w in cfg["windows"] if w["label"] == "activation_02_OG1")
    restart = validate_prefix(base, row)[-1]
    stage = base / "canary_0p05ps"
    if (stage / "process.json").exists():
        raise FileExistsError("Canary already attempted")
    topology_path = Path(cfg["topology"])
    topology = parmed.load_file(str(topology_path))
    initial = Rst7.open(str(base / row["seed"]))
    baseline = np.asarray(initial.coordinates).reshape(-1, 3).copy()
    active = list(AmberMask(topology, cfg["system"]["active_mask"]).Selected())
    movable = np.zeros(len(baseline), dtype=bool)
    movable[active] = True
    result = _run_stage(
        stage,
        Path(cfg["targets_plan"]["sander"]),
        topology_path,
        restart,
        cfg["targets_plan"]["environment"],
    )
    receipt = native_acceptance(stage, 100, cfg["temperature_gate_K"])
    frozen, _ = _checkpoint(result, baseline, movable, initial.box)
    receipt.update(frozen)
    receipt.update(
        pmf_included=False,
        sampling_converged=False,
        starting_checkpoint=str(restart),
        starting_checkpoint_sha256=digest(restart),
        integration_ps=0.05,
        approved_engine=cfg["targets_plan"]["sander"],
    )
    write_json(stage / "acceptance.json", receipt)


if __name__ == "__main__":
    main()
