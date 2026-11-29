"""Qualify actual frozen diagnostic wrappers against an excluded native canary."""

import copy
import json
import logging
from pathlib import Path
import shutil

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_umbrella_runtime import ensure_diagnostics, native_acceptance
from nyl12_covalent.relay_umbrella_analysis_io import load_block
from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow
from nyl12_covalent.relay_umbrella_diagnostics import NUMERIC_DIAGNOSTIC_COLUMNS

LOGGER = logging.getLogger(__name__)
PROJECT = Path("/data/jpc/projects/covalent-enzyme-design")
CAMPAIGN = (
    PROJECT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/three_cv_pipeline_qualification_20261129"
)


def main() -> None:
    """Clone accepted files, then use native acceptance/checkpoint/diagnostic/loader."""
    source = PROJECT / "qualification/runtime"
    native = source / "canary_outputs_attempt01/original"
    cfg = copy.deepcopy(
        json.loads((CAMPAIGN / "preparation/joint_controls/prepared.json").read_text())
    )
    plan = json.loads((source / "canary_plan.json").read_text())[0]
    assert plan["label"] == "original"
    batch_path = source / "canary_job/status.json"
    batch = json.loads(batch_path.read_text())
    assert batch["exit_status"] == 0 and batch["ended_utc"]
    accepted_canary = json.loads((source / "canary_acceptance.json").read_text())
    assert accepted_canary["passed"] and accepted_canary["PMF_inclusion"] is False
    out = CAMPAIGN / "real_block_diagnostics_qualification_verbena"
    out.mkdir()
    stage = out / "canary_original/01_native_canary_excluded"
    stage.mkdir(parents=True)
    mapping = {
        "run.mdout": "run.mdout",
        "restart.ncrst": "restart.ncrst",
        "coordinates.nc": "trajectory.nc",
        "umbrella_coordinate.dat": "umbrella_coordinate.dat",
    }
    for old, new in mapping.items():
        shutil.copy2(native / old, stage / new)
    for name in ["run.mdin", "umbrella.RST", "input.ncrst"]:
        shutil.copy2(source / "canary_inputs/original" / name, stage / name)
    shutil.copy2(source / "native_inputs/topology.prmtop", out / "topology.prmtop")
    evidence = out / "source_evidence"
    evidence.mkdir()
    shutil.copy2(native / "process.json", evidence / "native_process_original.json")
    shutil.copy2(batch_path, evidence / "canary_batch_process.json")
    process = json.loads((native / "process.json").read_text())
    assert process["exit_status"] == 0 and process["integration_steps"] == 100
    process.update(
        ended_utc=batch["ended_utc"],
        ended_utc_semantics="Accepted batch closure upper bound; individual native exit0 retained separately",
        original_process_sha256=digest(native / "process.json"),
        batch_process_sha256=digest(batch_path),
        native_outputs_cloned_without_rerun=True,
    )
    write_json(stage / "process.json", process)
    bias = dict(
        feature_names=["q_acyl", "q_act", "q_del"],
        centers_A=plan["centers_A"],
        force_constants=[25.0, 50.0, 25.0],
        outer_extent_A=10.0,
    )
    spec = dict(
        label=stage.name,
        kind="equil",
        steps=100,
        pmf_included=False,
        sampling_role="native_canary_permanently_excluded",
        bias=bias,
        input=str((stage / "run.mdin").relative_to(out)),
    )
    row = dict(
        label="canary_original",
        bias=bias,
        biased_cv_names=bias["feature_names"],
        stages=[spec],
    )
    cfg.update(
        windows=[row],
        topology=str(out / "topology.prmtop"),
        production_data=False,
        automatic_primary_analysis=False,
        qualification_only=True,
    )
    cfg["frozen_files_sha256"] = {
        str(p.relative_to(out)): digest(p)
        for p in [
            out / "topology.prmtop",
            stage / "run.mdin",
            stage / "umbrella.RST",
            stage / "input.ncrst",
            *evidence.iterdir(),
        ]
    }
    prepared = out / "prepared.json"
    write_json(prepared, cfg)
    (out / "prepared.sha256").write_text(digest(prepared) + "\n")
    write_json(
        out / "analysis_request.json",
        dict(
            windows=[row],
            path_3cv_A=cfg["path_3cv_A"],
            temperature_K=cfg["temperature_K"],
            physical_hamiltonian_sha256=cfg["physical_hamiltonian_sha256"],
            PMF_inclusion=False,
            qualification_only=True,
        ),
    )
    write_json(
        stage / "input_identity.json",
        dict(
            sha256={
                str(p): digest(p)
                for p in [
                    prepared,
                    out / "topology.prmtop",
                    stage / "input.ncrst",
                    stage / "run.mdin",
                    stage / "umbrella.RST",
                ]
            },
            environment=json.loads((source / "canary_environment.json").read_text()),
            seed_source="Unchanged accepted original native canary; no new MD",
        ),
    )
    topology = parmed.load_file(str(out / "topology.prmtop"))
    initial = Rst7.open(str(stage / "input.ncrst"))
    baseline = np.asarray(initial.coordinates).reshape(-1, 3)
    active = list(AmberMask(topology, cfg["system"]["active_mask"]).Selected())
    movable = np.zeros(len(baseline), bool)
    movable[active] = True
    receipt = native_acceptance(stage, 100, [225.0, 375.0])
    checkpoint, _ = _checkpoint(stage / "restart.ncrst", baseline, movable, initial.box)
    receipt.update(checkpoint)
    write_json(stage / "acceptance.json", receipt)
    write_json(
        stage / "sampling_role.json",
        dict(
            kind="equil",
            pmf_included=False,
            sampling_role="native_canary_permanently_excluded",
        ),
    )
    if not ensure_diagnostics(cfg, row, stage, topology):
        raise RuntimeError((stage / "analysis_outcome.json").read_text())
    block = load_block(
        stage / "analysis_acceptance.json",
        temperature=cfg["temperature_K"],
        hamiltonian=cfg["physical_hamiltonian_sha256"],
        diagnostic_columns=list(NUMERIC_DIAGNOSTIC_COLUMNS),
    )
    parity = validate_parity(block, RelayBiasWindow(**bias))
    assert block["values"].shape[0] == 10 and parity["evaluated_frames"] == 9
    assert block["native_cv_values_A"].shape == (10, 3)
    import nyl12_covalent.relay_umbrella_diagnostics as diagnostics

    result = dict(
        passed=True,
        host="verbena",
        native_acceptance=True,
        checkpoint=checkpoint,
        ensure_diagnostics=True,
        load_block=True,
        validate_parity=parity,
        frames=10,
        native_cv_shape=[10, 3],
        frozen_import_path=diagnostics.__file__,
        frozen_module_sha256=digest(Path(diagnostics.__file__)),
        PMF_inclusion=False,
        native_MD_rerun=False,
        prepared_sha256=digest(prepared),
        analysis_receipt_sha256=digest(stage / "analysis_acceptance.json"),
    )
    write_json(out / "acceptance.json", result)
    LOGGER.info(
        "PASS actual frozen native_acceptance/checkpoint/ensure_diagnostics/load_block/parity"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
