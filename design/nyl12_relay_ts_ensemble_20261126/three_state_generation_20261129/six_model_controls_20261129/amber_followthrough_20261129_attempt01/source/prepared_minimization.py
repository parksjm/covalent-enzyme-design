"""Minimize a validated prepared system with the unchanged matched Hamiltonian."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import parmed

from nyl12_covalent import design_model_relaxation as qualified
from nyl12_covalent.design_pa6_mapping import export_canonical_heavy
from nyl12_covalent.design_relaxation_topology import validate_four_ligand_topology


def minimize_prepared(output: Path, config: dict[str, Any]) -> dict[str, Any]:
    """Run one new native minimization after validating retained preparation.

    Args:
        output: Existing successful preparation directory, never minimized before.
        config: Exact matched relaxation paths and explicit GPU selector.

    Returns:
        Independent force acceptance and endpoint paths.
    """
    prepared = json.loads((output / "preparation_acceptance.json").read_text())
    if prepared["status"] != "prepared_without_minimization":
        raise ValueError("Require successful preparation without minimization")
    paths = qualified._paths(config)
    system = output / "system"
    release = output / "inputs/parameters"
    dry = validate_four_ligand_topology(system / "dry.prmtop", release, False)
    solvated = validate_four_ligand_topology(system / "complex.prmtop", release, True)
    if dry != prepared["dry_topology"] or solvated != prepared["solvated_topology"]:
        raise ValueError("Prepared topology audit changed")
    work = output / "minimization"
    work.mkdir(exist_ok=False)
    mdin = work / "min.in"
    mdin.write_text(qualified._mdin(int(solvated["atom_count"])))
    final = work / "min.rst7"
    argv = [
        str(paths["engine"]),
        "-O",
        "-i",
        str(mdin),
        "-p",
        str(system / "complex.prmtop"),
        "-c",
        str(system / "complex.rst7"),
        "-o",
        str(work / "min.out"),
        "-r",
        str(final),
        "-x",
        str(work / "min.nc"),
        "-inf",
        str(work / "min.mdinfo"),
    ]
    events: list[dict[str, Any]] = []
    qualified._process_record(output, "running", "minimization", events)
    result = qualified._run(
        argv,
        work,
        qualified._environment(paths, str(config["gpu"])),
        work / "engine.log",
        output / "command_log.jsonl",
        [mdin, system / "complex.prmtop", system / "complex.rst7", paths["engine"]],
        events,
    )
    qualified._process_record(
        output,
        "completed" if result.returncode == 0 else "failed",
        "minimization",
        events,
    )
    if result.returncode:
        raise RuntimeError(f"Amber minimization exited {result.returncode}")
    energy, rms = qualified._final_results((work / "min.out").read_text())
    endpoint = parmed.load_file(str(system / "complex.prmtop"), xyz=str(final))
    endpoint.strip(":WAT,Na+,Cl-")
    top, coords = work / "endpoint_complex.prmtop", work / "endpoint_complex.rst7"
    endpoint.save(str(top), overwrite=False)
    endpoint.save(str(coords), format="ncrst", overwrite=False)
    export = export_canonical_heavy(
        top, coords, system / "conversion.json", output / "relaxed.pdb"
    )
    endpoint.save(str(output / "relaxed_amber_sequential.pdb"), overwrite=False)
    record = dict(
        status="minimization_complete",
        final_energy_kcal_mol=energy,
        final_rms_gradient=rms,
        force_converged=rms <= qualified.DRMS_TARGET,
        canonical_export=export,
        formal_solute_charge=dry["formal_solute_charge"],
        salt=prepared["salt"],
        endpoint=str(output / "relaxed.pdb"),
    )
    (output / "scientific_acceptance.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    return record
