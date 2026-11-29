"""Qualify four immutable US heavy-context inputs with the native CPU engine."""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import sys
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import torch

ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = ROOT / "design/nyl12_relay_ts_ensemble_20261126"
OUT = Path(__file__).parent.resolve()
NAMES = ["later_shoulder_provisional"]


def sha(path: Path) -> str:
    """Return SHA256 of an existing artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, value: Any) -> None:
    """Create an immutable machine-readable receipt."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def atoms(path: Path) -> list[tuple[tuple[str, int, str], str, list[float]]]:
    """Read ordered PDB atom identities, residue names and coordinates."""
    return [
        (
            (s[21], int(s[22:26]), s[12:16].strip()),
            s[17:20],
            [float(s[a:b]) for a, b in [(30, 38), (38, 46), (46, 54)]],
        )
        for s in path.read_text().splitlines()
        if s.startswith(("ATOM  ", "HETATM"))
    ]


def main() -> None:
    """Export and execute native parser/feature checks without sampling."""
    torch.set_num_threads(1)
    manifest_path = BASE / "broader_pilot/k156_protected_pilot_20261127/manifest.json"
    manifest = json.loads(manifest_path.read_text())
    native = manifest["native"]
    engine = Path(native["generation_engine"]).parent
    sys.path.insert(0, str(engine))
    import data_utils

    policy_path = (
        ROOT
        / "docs/figures/nyl12_sequence_protection_20261127/canonical_protection_restored_K156_20261127.json"
    )
    policy = json.loads(policy_path.read_text())
    assert policy["counts"]["fixed_total"] == 101
    mask = native["mask"]
    assert mask == policy["mutable"]
    expected = [
        f"{c}{p}" for c in "ABCDEFGH" for p in range(1, 233 if c in "ABCD" else 97)
    ]
    mutable = set(native["redesigned_residues"].split())
    assert len(mutable) == 227 * 4
    ties = [s.split(",") for s in native["symmetry_residues"].split("|")]
    assert len(ties) == 227 and all(len(g) == 4 for g in ties)
    assert {n for g in ties for n in g} == mutable
    hard = {113, 156, 186, *range(221, 236), *range(272, 277)}
    for canonical in hard:
        for c in "ABCD" if canonical <= 232 else "EFGH":
            assert (
                f"{c}{canonical if canonical <= 232 else canonical - 232}"
                not in mutable
            )
    graph_paths = [
        BASE
        / "backbone_qualification"
        / f"exports_adapter_20261127_parent{n}_t5"
        / "derived_coordinates_and_typed_graph.json"
        for n in ["01", "03"]
    ]
    graphs = [json.loads(p.read_text()) for p in graph_paths]
    ligand_contract = [
        [tuple(k), r]
        for k, r in zip(graphs[0]["atom_keys"], graphs[0]["residue_names"], strict=True)
        if k[0] == "I"
    ]
    for g in graphs:
        assert [
            [tuple(k), r]
            for k, r in zip(g["atom_keys"], g["residue_names"], strict=True)
            if k[0] == "I"
        ] == ligand_contract
    source_hashes = {
        str(p): sha(p)
        for p in [
            manifest_path,
            policy_path,
            *graph_paths,
            Path(__file__),
            engine / "data_utils.py",
            engine / "model_utils.py",
            engine / "run.py",
            Path(native["checkpoint"]),
        ]
    }
    accepted = []
    reference_sequence = None
    for name in NAMES:
        source = OUT.parent / name
        dest = OUT / name
        dest.mkdir()
        pdb = dest / "ligandmpnn_input.pdb"
        lines = []
        for s in (source / "complex_heavy.pdb").read_text().splitlines():
            if s.startswith(("ATOM  ", "HETATM", "TER   ")) and s[21] in "EFGH":
                s = s[:22] + f"{int(s[22:26]) - 232:4d}" + s[26:]
            lines.append(s)
        with pdb.open("x") as handle:
            handle.write("\n".join(lines) + "\n")
        src_atoms, dst_atoms = atoms(source / "complex_heavy.pdb"), atoms(pdb)
        assert np.array_equal([a[2] for a in src_atoms], [a[2] for a in dst_atoms])
        assert [[a[0], a[1]] for a in dst_atoms if a[0][0] == "I"] == ligand_contract
        st = gemmi.read_structure(str(pdb))
        cif = dest / "ligandmpnn_input.cif"
        st.make_mmcif_document().write_file(str(cif))
        reread = gemmi.read_structure(str(cif))
        assert [
            (c.name, r.seqid.num, a.name, list(a.pos))
            for c in st[0]
            for r in c
            for a in r
        ] == [
            (c.name, r.seqid.num, a.name, list(a.pos))
            for c in reread[0]
            for r in c
            for a in r
        ]
        shutil.copy2(
            OUT.parent / "later_shoulder_atom_map.json",
            dest / "canonical_source_atom_map.json",
        )
        write(
            dest / "local_atom_map.json",
            [
                dict(
                    atom_key=a[0],
                    residue_name=a[1],
                    original_atom_id1based=m["original_atom_id1based"],
                )
                for a, m in zip(
                    dst_atoms,
                    json.loads(
                        (OUT.parent / "later_shoulder_atom_map.json").read_text()
                    ),
                    strict=True,
                )
            ],
        )
        protein, _, other, _, _ = data_utils.parse_PDB(
            str(pdb),
            device="cpu",
            parse_all_atoms=True,
            parse_atoms_with_zero_occupancy=True,
        )
        names = [
            f"{c}{p}"
            for c, p in zip(
                protein["chain_letters"], protein["R_idx"].tolist(), strict=True
            )
        ]
        assert names == expected and bool(protein["mask"].all())
        assert int(protein["Y_m"].sum()) == 33
        assert list(other.getNames()) == [k[2] for k, _ in ligand_contract]
        assert np.allclose(
            protein["Y"].numpy(), [a[2] for a in dst_atoms if a[0][0] == "I"], atol=4e-6
        )
        sequence = protein["S"].tolist()
        if reference_sequence is None:
            reference_sequence = sequence
        assert sequence == reference_sequence
        for control in [native["templates"][0], native["templates"][2]]:
            original = data_utils.parse_PDB(
                control["pdb"],
                device="cpu",
                parse_all_atoms=True,
                parse_atoms_with_zero_occupancy=True,
            )[0]
            assert original["S"].tolist() == sequence
        for c in "ABCD":
            assert (
                sequence[names.index(c + "1") : names.index(c + "232") + 1]
                == sequence[:232]
            )
        for c in "EFGH":
            assert (
                sequence[names.index(c + "1") : names.index(c + "96") + 1]
                == sequence[928:1024]
            )
        protein["chain_mask"] = torch.tensor([int(n in mutable) for n in names])
        features = data_utils.featurize(
            protein,
            cutoff_for_score=8.0,
            use_atom_context=True,
            number_of_ligand_atoms=25,
            model_type="ligand_mpnn",
        )
        assert int(features["chain_mask"].sum()) == 908
        effective_sc = features["xyz_37_m"] * (1 - features["chain_mask"][:, :, None])
        assert not effective_sc[0, features["chain_mask"][0].bool()].any()
        assert effective_sc[0, names.index("E1"), 9] > 0
        assert all(
            torch.isfinite(v).all() for v in features.values() if torch.is_tensor(v)
        )
        assert features["Y_m"].any()
        # Reindex the approved static graph by atom identity; do not infer new TS bonds.
        lookup = {a[0]: i for i, a in enumerate(dst_atoms)}
        g = graphs[0]
        assert set(lookup) == {tuple(k) for k in g["atom_keys"]}
        bonds = [
            [lookup[tuple(g["atom_keys"][i])], lookup[tuple(g["atom_keys"][j])], order]
            for i, j, order in g["typed_bonds"]
        ]
        assert not any(
            dst_atoms[i][0][0] != dst_atoms[j][0][0]
            and {dst_atoms[i][0][0], dst_atoms[j][0][0]} != {"I"}
            for i, j, _ in bonds
        )
        write(
            dest / "reference_connectivity.json",
            dict(
                atom_keys=[a[0] for a in dst_atoms],
                typed_bonds=bonds,
                source=str(graph_paths[0]),
                semantics="Static original reference connectivity only; not TS fractional bond orders; native LigandMPNN does not consume this graph",
            ),
        )
        row = dict(
            name=name,
            accepted=True,
            protein_rows=1312,
            missing_backbone_rows=0,
            ligand_heavy_atoms=33,
            fixed_rows=404,
            mutable_rows=908,
            ties=227,
            exact_source_heavy_coordinates=True,
            matches_original01_03_sequence=True,
            ligand_order_matches_original_contract=True,
            cif_roundtrip=True,
            mutable_sidechains_masked=True,
            fixed_Thr_OG1_retained=True,
            feature_shapes={
                k: list(v.shape) for k, v in features.items() if torch.is_tensor(v)
            },
            source_heavy_sha256=sha(source / "complex_heavy.pdb"),
            pdb_sha256=sha(pdb),
            cif_sha256=sha(cif),
        )
        write(dest / "acceptance.json", row)
        accepted.append(row)
    write(
        OUT / "qualification.json",
        dict(
            accepted=True,
            parents=accepted,
            source_hashes=source_hashes,
            native_python=sys.executable,
            native_torch_version=torch.__version__,
            gpu_used=False,
            sampled_sequences=0,
            model_forward_executed=False,
            checkpoint_loaded=False,
            remaining=[
                "No trained model forward or perturbation control executed on this plateau parent",
                "US sampling convergence, PES saddle and committor unverified",
            ],
            graph_semantics="Native parser/featurize consumes coordinates, atom elements/masks and chain indices; no covalent bond-order tensor. Reference graph sidecars preserve mature ends and substrate identities, not a TS graph certification.",
        ),
    )
    write(
        OUT / "generation_plan.json",
        dict(
            approved_for_launch=False,
            templates=[
                dict(id=r["name"], pdb=str(OUT / r["name"] / "ligandmpnn_input.pdb"))
                for r in accepted
            ],
            source_native_manifest=str(manifest_path),
            mask=mask,
            redesigned_residues=native["redesigned_residues"],
            symmetry_residues=native["symmetry_residues"],
            symmetry_weights=native["symmetry_weights"],
            current_pool_12_unchanged=True,
            scientific_scope="Single later shoulder provisional context; one tied sequence, thermally distinct coordinates. No exact D2 or RFD3.",
        ),
    )
    logging.info("Accepted native parser/featurize: %d/4 parents", len(accepted))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
