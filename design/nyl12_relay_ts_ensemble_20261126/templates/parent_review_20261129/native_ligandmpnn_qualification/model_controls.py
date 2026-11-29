"""Run trained native LigandMPNN feature visibility controls on CPU."""

from __future__ import annotations

import copy
import logging
import sys
from pathlib import Path

import torch

from qualify import BASE, NAMES, OUT, sha, write


def main() -> None:
    """Require mutable sidechain invisibility and fixed catalytic visibility."""
    import json

    torch.set_num_threads(1)
    m = json.loads(
        (BASE / "broader_pilot/k156_protected_pilot_20261127/manifest.json").read_text()
    )["native"]
    engine = Path(m["generation_engine"]).parent
    sys.path.insert(0, str(engine))
    from data_utils import featurize, parse_PDB
    from model_utils import ProteinMPNN

    checkpoint = torch.load(m["checkpoint"], map_location="cpu", weights_only=False)
    model = ProteinMPNN(
        node_features=128,
        edge_features=128,
        hidden_dim=128,
        num_encoder_layers=3,
        num_decoder_layers=3,
        k_neighbors=checkpoint["num_edges"],
        device="cpu",
        atom_context_num=checkpoint["atom_context_num"],
        model_type="ligand_mpnn",
        ligand_mpnn_use_side_chain_context=1,
    )
    model.load_state_dict(checkpoint["model_state_dict"])
    model.eval()
    mutable = set(m["redesigned_residues"].split())
    receipts = []
    with torch.no_grad():
        for name in NAMES:
            p = parse_PDB(
                str(OUT / name / "ligandmpnn_input.pdb"),
                device="cpu",
                parse_all_atoms=True,
                parse_atoms_with_zero_occupancy=True,
            )[0]
            names = [
                f"{c}{r}"
                for c, r in zip(p["chain_letters"], p["R_idx"].tolist(), strict=True)
            ]
            p["chain_mask"] = torch.tensor([int(n in mutable) for n in names])
            f = featurize(
                p,
                use_atom_context=True,
                number_of_ligand_atoms=checkpoint["atom_context_num"],
                model_type="ligand_mpnn",
            )
            baseline = model.features(f)
            changed = copy.deepcopy(f)
            changed["xyz_37"][0, p["chain_mask"].bool(), 5:, :] += 100
            mutable_result = model.features(changed)
            assert all(
                torch.equal(a, b) for a, b in zip(baseline, mutable_result, strict=True)
            )
            changed = copy.deepcopy(f)
            changed["xyz_37"][0, names.index("E1"), 9, 0] += 1
            fixed_result = model.features(changed)
            differences = [
                float((a.to(torch.float64) - b.to(torch.float64)).abs().max())
                for a, b in zip(baseline, fixed_result, strict=True)
            ]
            assert max(differences) > 0
            assert all(torch.isfinite(a).all() for a in baseline)
            receipts.append(
                dict(
                    name=name,
                    accepted=True,
                    all_native_features_identical_after_100A_mutable_sidechain_perturbation=True,
                    native_features_change_after_1A_fixed_Thr_OG1_perturbation=True,
                    fixed_perturbation_max_abs_differences=differences,
                    feature_shapes=[list(a.shape) for a in baseline],
                )
            )
            logging.info("Accepted model feature control %s", name)
    write(
        OUT / "model_feature_controls.json",
        dict(
            accepted=True,
            parents=receipts,
            model_state_loaded=True,
            full_encoder_decoder_executed=False,
            feature_forward_executed=True,
            gpu_used=False,
            sampled_sequences=0,
            checkpoint_metadata={
                k: v for k, v in checkpoint.items() if k != "model_state_dict"
            },
            hashes={
                str(p): sha(p)
                for p in [
                    Path(__file__),
                    OUT / "qualify.py",
                    Path(m["checkpoint"]),
                    engine / "model_utils.py",
                    engine / "data_utils.py",
                ]
            },
        ),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
