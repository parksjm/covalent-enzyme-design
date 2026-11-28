"""Exercise the actual frozen preparation API with a guarded new source overlay."""

import importlib.util
import json
from pathlib import Path
from types import ModuleType

import pytest

from nyl12_covalent import matched_original_boltz
from nyl12_covalent.matched_preparation_overlay import write_preparation_overlay


def load_overlay(tmp_path: Path) -> ModuleType:
    """Build and import an isolated preparation overlay."""
    canonical = Path(matched_original_boltz.__file__)
    destination = tmp_path / "overlay.py"
    hashes = write_preparation_overlay(canonical, destination)
    assert hashes["canonical_sha256"] == matched_original_boltz.sha(canonical)
    assert hashes["overlay_sha256"] == matched_original_boltz.sha(destination)
    spec = importlib.util.spec_from_file_location(
        "test_preparation_overlay", destination
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", ["relay_prot101_05", "relay_prot101_07"])
@pytest.mark.parametrize("seeds", [[20261126, 20261127], [2026112801, 2026112802]])
def test_actual_prepare(tmp_path: Path, name: str, seeds: list[int]) -> None:
    """Actual preparation preserves tetramer physics with arbitrary matched labels."""
    module = load_overlay(tmp_path)
    source = tmp_path / "source.a3m"
    source.write_text(
        ">q\n" + "A" * 232 + "G" * 96 + "\n>homolog\n" + "C" * 232 + "T" * 96 + "\n"
    )
    acceptance = tmp_path / "acceptance.json"
    acceptance.write_text(
        json.dumps({"status": "accepted", "precursor_a3m_sha256": module.sha(source)})
    )
    graph = tmp_path / "graph.json"
    graph.write_text(
        json.dumps(
            {
                "heavy_atoms": 33,
                "formal_charge": 0,
                "covalent_ES_bonds": [],
                "smiles": "PA6",
            }
        )
    )
    reference = tmp_path / "reference.json"
    reference.write_text("{}")
    plan = {
        "target_phi_sign": 1,
        "seeds": seeds,
        "ligand_graph_manifest": str(graph),
        "approved_reference_manifest": str(reference),
        "candidates": [
            {
                "candidate": name,
                "gpu_uuid": "GPU-test",
                "sequences": {"alpha": "A" * 232, "beta": "G" * 96},
                "precursor_a3m": str(source),
                "source_acceptance": str(acceptance),
            }
        ],
    }
    if seeds[0] == 2026112801:
        plan["matched_comparison"] = {"previous_seeds": [20261126, 20261127]}
    cases = module.prepare(plan, tmp_path / "out", name)
    assert [case.name for case in cases] == [f"{name}_seed_{seed}" for seed in seeds]
    for case in cases:
        receipt = json.loads((case / "case.json").read_text())
        proteins = json.loads(Path(receipt["input"]).read_text())["sequences"]
        assert proteins[0]["protein"]["id"] == list("ABCD")
        assert proteins[1]["protein"]["id"] == list("EFGH")
        assert proteins[2]["ligand"]["id"] == list("IJKL")


def test_invalid_seeds_precede_all_preparation_io(tmp_path: Path) -> None:
    """Invalid seeds fail before attempting even candidate/source prerequisites."""
    module = load_overlay(tmp_path)
    with pytest.raises(ValueError, match="two distinct"):
        module.prepare({"seeds": [1, 1]}, tmp_path / "out", "anything")
    assert not (tmp_path / "out").exists()


def test_overlay_guard_and_source_preservation(tmp_path: Path) -> None:
    """Canonical aliases, changed destinations and changed source fail explicitly."""
    source = Path(matched_original_boltz.__file__)
    before = source.read_bytes()
    with pytest.raises(ValueError, match="alias"):
        write_preparation_overlay(source, source)
    changed = tmp_path / "changed.py"
    changed.write_text("changed")
    with pytest.raises(ValueError, match="fresh unchanged"):
        write_preparation_overlay(source, changed)
    with pytest.raises(ValueError, match="exact guard"):
        write_preparation_overlay(changed, tmp_path / "new.py")
    local_source = tmp_path / "local_source.py"
    local_source.write_bytes(before)
    alias = tmp_path / "alias.py"
    alias.hardlink_to(local_source)
    with pytest.raises(ValueError, match="alias"):
        write_preparation_overlay(local_source, alias)
    assert source.read_bytes() == before
