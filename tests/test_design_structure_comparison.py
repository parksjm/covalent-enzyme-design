"""Meaningful canonical-map, rigid-fit and local-symmetry regression checks."""

from pathlib import Path

import numpy as np
import pytest

from nyl12_covalent.design_pa6_mapping import _pdb_atom_line
from nyl12_covalent.design_structure_comparison import (
    CORE,
    Protein,
    backbone_keys,
    catalytic_keys,
    compare,
    coordinates,
    fit,
    read_protein,
    rmsd,
    site_metrics,
    symmetry_variants,
)


def protein() -> Protein:
    """Make an asymmetric complete canonical protein with protected core."""
    rng = np.random.default_rng(5)
    keys = backbone_keys()
    for a, b in zip("ABCD", "EFGH", strict=True):
        keys += catalytic_keys(a, b)
    atoms = {k: rng.normal(size=3) * 10 for k in keys}
    residues = {(c, n): "ALA" for c, n, _ in keys}
    for c, n, _ in keys:
        if n in CORE:
            residues[c, n] = CORE[n][0]
    return Protein(atoms, residues)


def test_proper_fit_rotation_translation_and_reflection() -> None:
    """Recover rigid motion and reject a false reflected superposition."""
    x = np.random.default_rng(3).normal(size=(30, 3))
    rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    y = x @ rotation + [8.0, -3.0, 2.0]
    rot, trans = fit(x, y)
    assert rmsd(x @ rot + trans, y) < 1e-12
    reflected = x * [-1.0, 1.0, 1.0]
    rot, trans = fit(x, reflected)
    assert np.linalg.det(rot) == pytest.approx(1.0)
    assert rmsd(x @ rot + trans, reflected) > 0.5
    for a, b in [(x, y[:2]), (x[:2], y[:2]), (x[:, :2], y[:, :2])]:
        with pytest.raises(ValueError):
            fit(a, b)


def test_complete_comparison_is_invariant_to_mutation_and_rigid_motion() -> None:
    """Backbone correspondence survives mutable sidechains and residue changes."""
    ref = protein()
    rot = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    mobile = Protein(
        {k: v @ rot + [1.0, 2.0, 3.0] for k, v in ref.atoms.items()}, dict(ref.residues)
    )
    mobile.residues["A", 5] = "GLY"
    mobile.atoms["A", 5, "XX"] = np.ones(3)
    result = compare(mobile, ref)
    assert result["backbone_atom_count"] == 5248
    assert result["fixed_pairing_tetramer_backbone_rmsd_A"] < 1e-12
    assert len(result["pair_permutation_sensitivity"]) == 24
    assert result["best_pair_permutation"]["reference_ABCD_to_mobile"] == "ABCD"
    assert all(
        s["symmetry_after_backbone_fit_A"] < 1e-12 for s in result["catalytic_sites"]
    )
    # Correctly preserve physical alpha/beta pairing while reporting relabel sensitivity.
    mapping = dict(zip("ABCDEFGH", "BADCFEHG", strict=True))
    permuted = Protein(
        {(mapping[c], n, a): xyz for (c, n, a), xyz in ref.atoms.items()},
        {(mapping[c], n): r for (c, n), r in ref.residues.items()},
    )
    result = compare(permuted, ref)
    assert result["fixed_pairing_tetramer_backbone_rmsd_A"] > 1
    assert result["best_pair_permutation"]["tetramer_backbone_rmsd_A"] < 1e-12


def test_symmetry_and_catalytic_atom_offsets() -> None:
    """Local ring/carboxylate swaps do not masquerade as sidechain movement."""
    ref = protein()
    keys = catalytic_keys("A", "E")
    variant = symmetry_variants(keys)[-1]
    mobile = Protein(dict(ref.atoms), dict(ref.residues))
    for old, new in zip(keys, variant, strict=True):
        mobile.atoms[old] = ref.atoms[new]
    result = site_metrics(mobile, ref, "A", "E", np.eye(3), np.zeros(3))
    assert result["named_after_backbone_fit_A"] > 1
    assert result["symmetry_after_backbone_fit_A"] == pytest.approx(0.0)
    assert result["independent_site_fit_A"] < 1e-12
    mobile.atoms["A", 186, "ND2"] = ref.atoms["A", 186, "ND2"] + [2.0, 0.0, 0.0]
    result = site_metrics(mobile, ref, "A", "E", np.eye(3), np.zeros(3))
    nd2 = next(
        a
        for a in result["atoms"]
        if a["canonical_residue"] == 186 and a["atom"] == "ND2"
    )
    assert nd2["shift_after_backbone_fit_A"] == pytest.approx(2.0)
    mobile.residues["A", 186] = "ASP"
    with pytest.raises(ValueError, match="identity mismatch"):
        site_metrics(mobile, ref, "A", "E", np.eye(3), np.zeros(3))
    del mobile.atoms["A", 3, "O"]
    with pytest.raises(ValueError, match="Missing required atoms"):
        coordinates(mobile, backbone_keys())


def test_explicit_numbering_parser_and_rejections(tmp_path: Path) -> None:
    """A mature beta Thr1 maps to canonical233 without auto-detection."""
    p = tmp_path / "protein.pdb"
    line = _pdb_atom_line("ATOM", 1, "OG1", "THR", "E", 1, 1.0, 2.0, 3.0, "O")
    p.write_text(line + "\n")
    assert ("E", 233, "OG1") in read_protein(p, mature_local=True).atoms
    assert ("E", 1, "OG1") in read_protein(p, mature_local=False).atoms
    p.write_text(line + "\n" + line + "\n")
    with pytest.raises(ValueError, match="Duplicate"):
        read_protein(p, mature_local=True)
    p.write_text(line[:16] + "A" + line[17:] + "\n")
    with pytest.raises(ValueError, match="Alternate"):
        read_protein(p, mature_local=True)
    p.write_text("")
    with pytest.raises(ValueError, match="Empty"):
        read_protein(p, mature_local=True)


def test_cli_writes_all_states_parents_sites_and_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Exercise real output aggregation without redoing36large geometry fits."""
    import json
    import sys

    from scripts import analyze_design_structure_comparison as cli

    template_dir = tmp_path / "templates"
    template_dir.mkdir()
    templates = []
    for name in ["maximum_bin_primary_01", "earlier_shoulder_primary_04", "later"]:
        path = template_dir / f"{name}.pdb"
        path.write_text("fixture\n")
        templates.append({"id": name, "pdb": str(path)})
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"templates": templates}))
    inspection = tmp_path / "inspection"
    inspection.mkdir()
    mapping = {
        f"{c}:{n}": f"{c}:{n if c in 'ABCD' else n - 232}"
        for c, n, a in backbone_keys()
    }
    for variant in ["WT", "relay20261129_04", "relay20261129_22", "future_design_99"]:
        for seed in [1, 2]:
            directory = inspection / f"{variant}_seed_{seed}"
            directory.mkdir()
            (directory / "physical_pairing.json").write_text(
                json.dumps(
                    {
                        "physical_pairs_verified": True,
                        "physical_pairs": dict(zip("ABCD", "EFGH", strict=True)),
                    }
                )
            )
            for state in ["before", "after"]:
                p = directory / f"{state}_biological_Thr233.pdb"
                p.write_text("fixture\n")
                p.with_suffix(".mapping.json").write_text(
                    json.dumps({"biological_to_mature_local": mapping})
                )
    parents = tmp_path / "source_parents.json"
    source_mapping = {
        "WT": None,
        "relay20261129_04": "maximum_bin_primary_01",
        "relay20261129_22": "later",
        "future_design_99": "later",
    }
    parents.write_text(json.dumps(source_mapping))
    fixture = protein()
    result = compare(fixture, fixture)
    monkeypatch.setattr(cli, "read_protein", lambda *a, **kw: fixture)
    monkeypatch.setattr(cli, "compare", lambda *a: result)
    output = tmp_path / "output"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "analyze",
            "--manifest",
            str(manifest),
            "--inspection",
            str(inspection),
            "--output",
            str(output),
            "--source-parents",
            str(parents),
            "--expected-models",
            "8",
        ],
    )
    cli.main()
    report = json.loads((output / "comparison.json").read_text())
    assert len(report["comparisons"]) == 48
    assert len(report["input_sha256"]) == 45
    assert len((output / "catalytic_sites.csv").read_text().splitlines()) == 193
    assert len((output / "catalytic_residues.csv").read_text().splitlines()) == 1153
    assert sum(r["is_source_parent"] for r in report["comparisons"]) == 12
    with pytest.raises(FileExistsError):
        cli.run(manifest, inspection, output, parents, 8)
    with pytest.raises(ValueError, match="Expected 8 models"):
        cli.run(manifest, template_dir, tmp_path / "missing", parents, 8)
    for label, bad in [
        ("missing_variant", {"WT": None}),
        ("changed_parent", {**source_mapping, "future_design_99": "missing"}),
        ("wt_parent", {**source_mapping, "WT": "later"}),
    ]:
        parents.write_text(json.dumps(bad))
        with pytest.raises(ValueError, match="mapping|WT source"):
            cli.run(manifest, inspection, tmp_path / label, parents, 8)
