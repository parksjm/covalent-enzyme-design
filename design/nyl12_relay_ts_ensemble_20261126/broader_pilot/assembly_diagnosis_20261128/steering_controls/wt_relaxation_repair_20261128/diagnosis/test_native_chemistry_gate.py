"""Geometry corruption, atom ordering, missing-center and real-control checks."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "native_chemistry_gate", HERE / "native_chemistry_gate.py"
)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def cif(
    tmp_path: Path,
    atoms: dict[str, tuple[float, float, float]],
    residue: str = "ALA",
    reverse: bool = False,
) -> Path:
    """Write a minimal valid project-parser CIF with controllable atom order."""
    fields = "group_PDB id type_symbol label_atom_id label_comp_id auth_asym_id auth_seq_id Cartn_x Cartn_y Cartn_z B_iso_or_equiv pdbx_PDB_model_num label_alt_id".split()
    items = list(atoms.items())
    if reverse:
        items.reverse()
    rows = ["data_test", "loop_"] + ["_atom_site." + f for f in fields]
    for i, (name, xyz) in enumerate(items, 1):
        rows.append(
            f"ATOM {i} {name[0]} {name} {residue} A 1 {xyz[0]} {xyz[1]} {xyz[2]} 90 1 ."
        )
    path = tmp_path / "input.cif"
    path.write_text("\n".join(rows + ["#"]) + "\n")
    return path


@pytest.fixture
def atoms() -> dict[str, tuple[float, float, float]]:
    """Return a positive-volume center with physical broad backbone distances."""
    return {
        "CA": (0, 0, 0),
        "N": (1.4, 0, 0),
        "C": (0, 1.5, 0),
        "O": (0, 2.7, 0),
        "CB": (0, 0, 1.5),
    }


@pytest.mark.parametrize("reverse", [False, True])
def test_valid_order_independent(tmp_path: Path, atoms: dict, reverse: bool) -> None:
    report = gate.audit(cif(tmp_path, atoms, reverse=reverse), tmp_path / "out.json")
    assert report["accepted"]
    assert report["checked"]["alpha"] == 1
    with pytest.raises(FileExistsError):
        gate.audit(tmp_path / "input.cif", tmp_path / "out.json")


@pytest.mark.parametrize(
    "change,category",
    [
        ({"O": (0, 8, 0)}, "backbone_bond"),
        ({"CB": (0, 0, -1.5)}, "alpha_inverted"),
        ({"CB": (1, 1, 0)}, "alpha_degenerate"),
        ({"CB": (float("nan"), 0, 1)}, "nonfinite_coordinate"),
    ],
)
def test_corruption_rejected(
    tmp_path: Path, atoms: dict, change: dict, category: str
) -> None:
    atoms.update(change)
    report = gate.audit(cif(tmp_path, atoms), tmp_path / "out.json")
    assert not report["accepted"]
    assert report["violation_counts"][category]
    json.loads((tmp_path / "out.json").read_text())


@pytest.mark.parametrize(
    "residue,extras",
    [
        ("THR", {"OG1": (1, 0, 1.5), "CG2": (0, -1, 1.5)}),
        ("ILE", {"CG1": (1, 0, 1.5), "CG2": (0, -1, 1.5)}),
    ],
)
def test_beta_stereocenter_and_missing(
    tmp_path: Path, atoms: dict, residue: str, extras: dict
) -> None:
    atoms.update(extras)
    report = gate.audit(cif(tmp_path, atoms, residue), tmp_path / "good.json")
    assert report["accepted"]
    atoms.pop("CG2")
    report = gate.audit(cif(tmp_path, atoms, residue), tmp_path / "missing.json")
    assert report["violation_counts"]["missing_atoms"] == 1


def test_gly_and_parser_error(tmp_path: Path, atoms: dict) -> None:
    atoms.pop("CB")
    assert gate.audit(cif(tmp_path, atoms, "GLY"), tmp_path / "gly.json")["accepted"]
    (tmp_path / "bad.cif").write_text("not a cif")
    report = gate.audit(tmp_path / "bad.cif", tmp_path / "bad.json")
    assert report["violation_counts"] == {"parse_error": 1, "no_protein": 1}


@pytest.mark.parametrize("seed,accepted", [("2026112801", True), ("2026112802", False)])
def test_real_wt_controls(tmp_path: Path, seed: str, accepted: bool) -> None:
    path = (
        HERE.parents[1]
        / "phase2/results"
        / f"WT_seed_{seed}/amber/original_native_prediction.cif"
    )
    report = gate.audit(path, tmp_path / "out.json")
    assert report["accepted"] is accepted
    assert report["checked"]["alpha"] == 1168
    if not accepted:
        assert report["violation_counts"]["alpha_inverted"] == 70
        assert report["violations_truncated"]


def test_cli(tmp_path: Path, atoms: dict, monkeypatch: pytest.MonkeyPatch) -> None:
    path = cif(tmp_path, atoms)
    monkeypatch.setattr(
        sys,
        "argv",
        ["gate", "--input", str(path), "--output", str(tmp_path / "out.json")],
    )
    with pytest.raises(SystemExit) as error:
        gate.main()
    assert error.value.code == 0


@pytest.mark.parametrize("seed,accepted", [("2026112801", True), ("2026112802", False)])
def test_postmin_pdb(tmp_path: Path, seed: str, accepted: bool) -> None:
    """Apply the same chemistry gate to canonical mature endpoint exports."""
    path = (
        HERE.parents[1]
        / "phase2/results"
        / f"WT_seed_{seed}/amber/postprocess/canonical_before_after/WT_seed_{seed}_after/canonical_mature_local.pdb"
    )
    assert gate.audit(path, tmp_path / "postmin.json")["accepted"] is accepted


@pytest.mark.parametrize("residue,branch", [("THR", "OG1"), ("ILE", "CG1")])
def test_beta_mirror(tmp_path: Path, atoms: dict, residue: str, branch: str) -> None:
    """Invert only beta geometry while preserving alpha geometry."""
    atoms.update({branch: (1, 0, 1.5), "CG2": (0, 1, 1.5)})
    report = gate.audit(cif(tmp_path, atoms, residue), tmp_path / "out.json")
    center = "threonine_beta" if residue == "THR" else "isoleucine_beta"
    assert report["violation_counts"][center + "_inverted"] == 1
    assert "alpha_inverted" not in report["violation_counts"]


@pytest.mark.parametrize("alias,canonical", list(gate.ALIASES.items()))
def test_amber_aliases(tmp_path: Path, atoms: dict, alias: str, canonical: str) -> None:
    """Protonation/disulfide labels retain input identity but share physical QC."""
    good = gate.audit(cif(tmp_path, atoms, canonical), tmp_path / "canonical.json")
    alias_good = gate.audit(cif(tmp_path, atoms, alias), tmp_path / "alias.json")
    assert alias_good["accepted"] and alias_good["checked"] == good["checked"]
    atoms["O"] = (0, 8, 0)
    bad = gate.audit(cif(tmp_path, atoms, alias), tmp_path / "bad.json")
    assert bad["violation_counts"]["backbone_bond"] == 1
    assert bad["violations"][0]["resname"] == alias
    assert bad["violations"][0]["classified_resname"] == canonical
