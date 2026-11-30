"""Meaningful denominator and strict sequence mapping regression checks."""

from pathlib import Path

import pytest

from nyl12_covalent.design_sequence_recovery import (
    analyze_recovery,
    mapped_positions,
    precursor_from_copies,
)


def copies(precursor: str) -> str:
    """Build canonical eight-chain test assembly."""
    return ":".join([precursor[:232]] * 4 + [precursor[232:]] * 4)


def test_recovery_excludes_protected_inflation() -> None:
    reference = "A" * 328
    altered = "C" + "A" * 231 + "C" + "A" * 95
    result = analyze_recovery(
        reference,
        [
            {"candidate_id": "mut", "sequence": copies(altered), "mutation_count": 2},
            {"candidate_id": "wt", "sequence": copies(reference)},
        ],
        {1, 233},
    )
    row = result["candidates"][0]
    assert row["mutable_identity_pct"] == 0
    assert row["full_identity_pct"] == pytest.approx(326 / 328 * 100)
    assert row["alpha_mutations"] == row["beta_mutations"] == 1
    assert row["protected_identity_pct"] == 100
    assert result["per_position"][0]["frequencies"] == {"A": 0.5, "C": 0.5}
    assert result["per_position"][232]["local_position"] == 1
    assert result["summary"]["mutable"]["mean_identity_pct"] == 50


@pytest.mark.parametrize(
    "sequence",
    [
        "A" * 328,
        copies("A" * 327),
        copies("X" * 328),
        ":".join(["C" * 232] + ["A" * 232] * 3 + ["A" * 96] * 4),
    ],
)
def test_reject_invalid_assemblies(sequence: str) -> None:
    with pytest.raises(ValueError):
        precursor_from_copies(sequence)


@pytest.mark.parametrize(
    "mask",
    [
        {"alpha": [1]},
        {"alpha": [0], "beta": []},
        {"alpha": [], "beta": [97]},
        {"alpha": [1, 1], "beta": []},
        {"alpha": [], "beta": []},
        {"alpha": [True], "beta": []},
    ],
)
def test_reject_invalid_masks(mask: dict[str, list[int]]) -> None:
    with pytest.raises(ValueError):
        mapped_positions(mask)


def test_beta_mapping() -> None:
    assert mapped_positions({"alpha": [232], "beta": [1, 96]}) == {232, 233, 328}


@pytest.mark.parametrize(
    "reference,mutable,samples",
    [
        ("A" * 327, {1}, [{"candidate_id": "x", "sequence": copies("A" * 328)}]),
        ("A" * 328, {0}, [{"candidate_id": "x", "sequence": copies("A" * 328)}]),
        (
            "A" * 328,
            set(range(1, 329)),
            [{"candidate_id": "x", "sequence": copies("A" * 328)}],
        ),
        ("A" * 328, {1}, []),
    ],
)
def test_reject_invalid_analysis_inputs(
    reference: str, mutable: set[int], samples: list[dict]
) -> None:
    with pytest.raises(ValueError):
        analyze_recovery(reference, samples, mutable)


def test_reject_metadata_and_duplicate_identifier_mismatches() -> None:
    sample = {"candidate_id": "x", "sequence": copies("A" * 328)}
    for samples in [
        [sample, sample],
        [{**sample, "alpha_sequence": "C" * 232}],
        [{**sample, "mutation_count": 1}],
    ]:
        with pytest.raises(ValueError):
            analyze_recovery("A" * 328, samples, {1})


def test_protected_mutation_is_reported_without_silent_filtering() -> None:
    result = analyze_recovery(
        "A" * 328, [{"candidate_id": "x", "sequence": copies("AC" + "A" * 326)}], {1}
    )
    assert result["acceptance"]["protected_retained"] is False
    assert result["candidates"][0]["protected_mutations"] == 1


def test_cli_writes_immutable_recovery_artifacts(tmp_path: Path) -> None:
    """Exercise native FASTA/mask/pool adapter and retained CSV/JSON outputs."""
    import importlib.util
    import json
    from pathlib import Path

    path = Path(__file__).parents[1] / "scripts/analyze_design_sequence_recovery.py"
    spec = importlib.util.spec_from_file_location("recovery_cli", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    generation = tmp_path / "generation"
    fasta = generation / "generation_01/seqs/ligandmpnn_input.fa"
    fasta.parent.mkdir(parents=True)
    fasta.write_text(">native\n" + copies("A" * 328) + "\n")
    (generation / "manifest.json").write_text(
        json.dumps({"templates": [{}], "mask": {"alpha": [1], "beta": [1]}})
    )
    (generation / "deduplicated_pool.json").write_text(
        json.dumps([{"candidate_id": "x", "sequence": copies("A" * 328)}])
    )
    output = tmp_path / "result"
    args = [
        "--generation",
        str(generation),
        "--output",
        str(output),
        "--expected-count",
        "1",
    ]
    assert module.main(args) == 0
    assert json.loads((output / "recovery.json").read_text())["sample_count"] == 1
    assert len((output / "per_position.csv").read_text().splitlines()) == 329
    with pytest.raises(FileExistsError):
        module.main(args)
    with pytest.raises(ValueError, match="Pool size"):
        module.main(args[:-1] + ["2"])
