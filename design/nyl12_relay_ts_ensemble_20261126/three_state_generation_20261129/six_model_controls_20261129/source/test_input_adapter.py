"""Offline native-input payload and exact argument verification."""

import copy
import json
from pathlib import Path

import pytest

import input_adapter as adapter

BASE = Path(__file__).resolve().parents[1]
CONFIG = json.loads((BASE / "config.json").read_text())


def test_all_prepared_sources_and_native_queries() -> None:
    """Validate protected tied sequences, ligand copies, source pins and native MSA request."""
    assert adapter.validate(CONFIG)["cases"] == 6
    assert {r["mutation_count"] for r in CONFIG["candidates"]} == {0, 101, 104}


@pytest.mark.parametrize("case", CONFIG["cases"])
def test_exact_native_arguments(case: dict) -> None:
    """Match the qualified payload while permitting only declared fresh seeds/paths."""
    argv = adapter.native_command(CONFIG, case)
    for flag, expected in [
        ("--step_scale", "1.5"),
        ("--recycling_steps", "3"),
        ("--sampling_steps", "200"),
        ("--diffusion_samples", "1"),
        ("--seed", str(case["seed"])),
    ]:
        assert argv[argv.index(flag) + 1] == expected
    assert {
        "--use_potentials",
        "--no_kernels",
        "--use_msa_server",
        "--write_full_pae",
        "--write_full_pde",
    } <= set(argv)
    assert "--use_colabfold_search" not in argv


@pytest.mark.parametrize("change", ["ligands", "sequence", "templates", "msa"])
def test_bad_payload_rejected(change: str) -> None:
    """Reject wrong queries, substrate copies, templates and WT alignment reuse."""
    case = CONFIG["cases"][2]
    row = next(r for r in CONFIG["candidates"] if r["candidate"] == case["candidate"])
    document = json.loads(Path(case["input"]).read_text())
    msa = [entity["protein"]["msa"] for entity in document["sequences"][:2]]
    if change == "ligands":
        document["sequences"][2]["ligand"]["id"] = ["I"]
    elif change == "sequence":
        document["sequences"][0]["protein"]["sequence"] = CONFIG["candidates"][0][
            "alpha_sequence"
        ]
    elif change == "templates":
        document["templates"] = []
    else:
        document["sequences"][0]["protein"]["msa"] = "old_WT.csv"
    with pytest.raises(ValueError):
        adapter.document_check(document, row, msa)


def test_no_unreleased_seed_or_msa_bypass() -> None:
    """Reject expanded seeds and absent fresh native alignment prerequisites."""
    case = copy.deepcopy(CONFIG["cases"][0])
    case["seed"] = 7
    with pytest.raises(ValueError):
        adapter.native_command(CONFIG, case)
    with pytest.raises(FileNotFoundError):
        adapter.validate(CONFIG, check_msa=True)


def test_matching_fresh_msa_receipt(tmp_path: Path) -> None:
    """Verify positive query-alignment gating using locally created native CSV fixtures."""
    config = copy.deepcopy(CONFIG)
    request = json.loads(Path(config["server_request"]).read_text())
    request["output_directory"] = str(tmp_path / "msa_output")
    directory = Path(request["output_directory"])
    (directory / "msa").mkdir(parents=True)
    request_path = tmp_path / "request.json"
    request_path.write_text(json.dumps(request))
    config["server_request"] = str(request_path)
    pins = {}
    for name, target in request["targets"].items():
        for index, query in enumerate(target.values()):
            path = directory / "msa" / f"{name}_{index}.csv"
            path.write_text(
                "key,sequence\n0," + query + "\n-1," + "-" * len(query) + "\n"
            )
            pins[str(path)] = adapter.digest(path)
    (directory / "ready.json").write_text(
        json.dumps(
            dict(
                status="ready",
                request_sha256=adapter.digest(request_path),
                input_sha256=pins,
            )
        )
    )
    for case in config["cases"]:
        document = json.loads(Path(case["input"]).read_text())
        for index, entity in enumerate(document["sequences"][:2]):
            entity["protein"]["msa"] = str(
                directory / "msa" / f"{case['candidate']}_{index}.csv"
            )
        path = tmp_path / f"{case['identity']}.yaml"
        path.write_text(json.dumps(document))
        case["input"] = str(path)
        config["input_sha256"][str(path)] = adapter.digest(path)
    assert (
        adapter.validate(config, check_msa=True)["MSA_status"]
        == "query-alignment audited"
    )
