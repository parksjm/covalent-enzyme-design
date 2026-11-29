"""Resume unchanged prepared WT minimization using short local engine filenames."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
from typing import Any

from wt_followthrough import chemical_gate, digest, journal, validate_release, write


def stage_links(prepared: Path, output: Path) -> list[str]:
    """Bind immutable prepared input bytes to short engine-local filenames."""
    output.mkdir(parents=True, exist_ok=False)
    for name, source in {
        "system.prmtop": prepared / "system/complex.prmtop",
        "system.rst7": prepared / "system/complex.rst7",
    }.items():
        (output / name).symlink_to(source)
        if digest(output / name) != digest(source):
            raise ValueError("Prepared input alias changed content")
    shutil.copy2(prepared / "minimization/min.in", output / "min.in")
    if digest(output / "min.in") != digest(prepared / "minimization/min.in"):
        raise ValueError("Prepared minimization input changed")
    return [
        "-O",
        "-i",
        "min.in",
        "-p",
        "system.prmtop",
        "-c",
        "system.rst7",
        "-o",
        "min.out",
        "-r",
        "min.rst7",
        "-x",
        "min.nc",
        "-inf",
        "min.mdinfo",
    ]


def run_case(config: dict[str, Any], seed: int, gpu: str) -> dict[str, Any]:
    """Run exact prepared minimization, then unchanged geometry and strict chemistry."""
    import parmed
    from nyl12_covalent.design_case_postprocessing import process_design_case
    from nyl12_covalent.design_model_relaxation import (
        _environment,
        _final_results,
        _run,
    )
    from nyl12_covalent.design_pa6_mapping import export_canonical_heavy

    validate_release(config)
    name = f"WT_seed_{seed}"
    prepared_case = Path(config["prepared_cases"][str(seed)])
    before_chemistry = json.loads((prepared_case / "chemistry_before.json").read_text())
    native_gate = json.loads(
        (prepared_case / "native_gate/native_gate.json").read_text()
    )
    if not before_chemistry["accepted"] or not native_gate["accepted"]:
        raise ValueError("Prepared WT must pass strict native chemistry and assembly")
    prepared = prepared_case / "amber/relaxation"
    out = Path(config["output"]) / name
    mini = out / "minimization"
    args = stage_links(prepared, mini)
    template = json.loads(Path(config["amber_template"]).read_text())
    cfg = template["relaxation_config"]
    paths = {key: Path(cfg[key]) for key in ("amberhome", "engine")}
    env = _environment(paths, gpu)
    events: list[dict[str, Any]] = []
    process = _run(
        [str(paths["engine"]), *args],
        mini,
        env,
        mini / "engine.log",
        out / "command_log.jsonl",
        [
            mini / "min.in",
            mini / "system.prmtop",
            mini / "system.rst7",
            paths["engine"],
        ],
        events,
    )
    write(
        out / "process_acceptance.json",
        {"exit_status": process.returncode, "events": events},
    )
    if process.returncode:
        raise RuntimeError(f"Prepared Amber minimization exited {process.returncode}")
    energy, rms = _final_results((mini / "min.out").read_text())
    endpoint = parmed.load_file(str(mini / "system.prmtop"), xyz=str(mini / "min.rst7"))
    endpoint.strip(":WAT,Na+,Cl-")
    topology, restart = mini / "endpoint_complex.prmtop", mini / "endpoint_complex.rst7"
    endpoint.save(str(topology), overwrite=False)
    endpoint.save(str(restart), format="ncrst", overwrite=False)
    conversion = prepared / "system/conversion.json"
    export_canonical_heavy(topology, restart, conversion, out / "relaxed.pdb")
    post = out / "postprocess"
    report = process_design_case(
        case=name,
        target_phi_sign=1,
        topology=topology,
        before_restart=prepared / "system/dry.rst7",
        after_restart=restart,
        conversion=conversion,
        output_dir=post,
        legacy_processor=Path(template["legacy_processor"]),
        whole_context_mapping=Path(cfg["mapping"]),
        source_mol2=Path(cfg["mol2"]),
    )
    after_pdb = (
        post / "canonical_before_after" / f"{name}_after/canonical_mature_local.pdb"
    )
    chemistry = chemical_gate(config, after_pdb, out / "chemistry_after.json")
    row = {
        "candidate": "WT",
        "seed": seed,
        "native_accepted": True,
        "chemical_after_accepted": chemistry["accepted"],
        "force_converged": rms <= 0.05,
        "positive_ab_before": report["snapshots"]["before"]["assigned_ab_count"],
        "positive_ab_after": report["snapshots"]["after"]["assigned_ab_count"],
        "final_energy": energy,
        "final_rms_gradient": rms,
        "prepared_source": str(prepared),
        "chemistry_before": before_chemistry,
        "chemistry_after": chemistry,
        "postprocess": str(post),
        "method_delta": "Engine path arguments only; original prepared topology/restart/mdin unchanged",
    }
    write(out / "progression.json", row)
    write(Path(config["output"]) / f"worker_{seed}.json", {"result": row})
    return row


def main() -> None:
    """Execute one source-pinned prepared WT attempt on its reserved GPU."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument(
        "--seed", type=int, choices=(2026112801, 2026112802), required=True
    )
    parser.add_argument("--gpu", choices=("0", "1"), required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    journal(
        config,
        "intent",
        f"Prepared WT relative-path minimization {args.seed}",
        "Root-reviewed unchanged scientific protocol",
    )
    try:
        row = run_case(config, args.seed, args.gpu)
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        out = Path(config["output"])
        out.mkdir(parents=True, exist_ok=True)
        write(
            out / f"worker_{args.seed}_failed.json",
            {"error_type": type(exc).__name__, "error": str(exc)},
        )
        journal(config, "outcome", f"Prepared WT {args.seed} failed", str(exc))
        raise
    journal(config, "outcome", f"Prepared WT {args.seed}", json.dumps(row))


if __name__ == "__main__":
    main()
