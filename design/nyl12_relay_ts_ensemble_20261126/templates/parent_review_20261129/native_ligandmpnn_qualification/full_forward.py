"""Qualify full native-sequence forward scoring with matched ligand controls."""

from __future__ import annotations

import copy
import json
import logging
import sys
from pathlib import Path

import torch

from qualify import BASE, NAMES, OUT, sha, write


def main() -> None:
    """Score existing WT sequences on CPU without sequence sampling."""
    torch.set_num_threads(1)
    native = json.loads(
        (BASE / "broader_pilot/k156_protected_pilot_20261127/manifest.json").read_text()
    )["native"]
    engine = Path(native["generation_engine"]).parent
    sys.path.insert(0, str(engine))
    from data_utils import featurize, parse_PDB
    from model_utils import ProteinMPNN

    checkpoint = torch.load(
        native["checkpoint"], map_location="cpu", weights_only=False
    )
    torch.manual_seed(20261128)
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
    mutable = set(native["redesigned_residues"].split())
    results = []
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
            torch.manual_seed(20261128)
            randn = torch.randn(1, len(names), device="cpu")
            outputs = []
            for displacement in [0.0, 0.5]:
                q = copy.deepcopy(p)
                q["Y"][:, 0] += displacement
                f = featurize(
                    q,
                    use_atom_context=True,
                    number_of_ligand_atoms=checkpoint["atom_context_num"],
                    model_type="ligand_mpnn",
                )
                f.update(
                    batch_size=1,
                    randn=randn.clone(),
                    symmetry_residues=[
                        [names.index(n) for n in group.split(",")]
                        for group in native["symmetry_residues"].split("|")
                    ],
                )
                outputs.append(model.score(f, use_sequence=True))
            original, perturbed = outputs
            for output in outputs:
                assert torch.equal(output["S"], p["S"][None])
                assert all(
                    torch.isfinite(output[k]).all() for k in ["logits", "log_probs"]
                )
            assert torch.equal(original["decoding_order"], perturbed["decoding_order"])
            differences = (original["logits"] - perturbed["logits"]).abs()
            assert float(differences.max()) > 1e-6
            nll = -torch.gather(
                original["log_probs"], 2, original["S"][:, :, None].long()
            ).squeeze(-1)
            payload = OUT / name / "native_sequence_forward.pt"
            if payload.exists():
                raise FileExistsError(payload)
            torch.save(
                dict(baseline=original, ligand_translated_0_5A_x=perturbed), payload
            )
            results.append(
                dict(
                    name=name,
                    accepted=True,
                    finite_native_logits=True,
                    native_sequence_unchanged=True,
                    matched_decoding_order=True,
                    ligand_translation_A=[0.5, 0, 0],
                    max_absolute_ligand_perturbation_logit_change=float(
                        differences.max()
                    ),
                    mean_absolute_ligand_perturbation_logit_change=float(
                        differences.mean()
                    ),
                    native_full_mean_nll=float(nll.mean()),
                    native_mutable_mean_nll=float(
                        nll[0, p["chain_mask"].bool()].mean()
                    ),
                    output_path=str(payload),
                    output_sha256=sha(payload),
                )
            )
            logging.info(
                "Accepted full trained forward %s; ligand influence=%g",
                name,
                float(differences.max()),
            )
    write(
        OUT / "full_forward_acceptance.json",
        dict(
            accepted=True,
            parents=results,
            device="cpu",
            cuda_visible_devices="",
            seed=20261128,
            full_encoder_decoder_executed=True,
            sampled_sequences=0,
            context="Coordinate/element cloud only; no bond-order or energetic model",
            checkpoint_metadata={
                k: v for k, v in checkpoint.items() if k != "model_state_dict"
            },
            source_hashes={
                str(p): sha(p)
                for p in [
                    Path(__file__),
                    OUT / "qualify.py",
                    Path(native["checkpoint"]),
                    engine / "data_utils.py",
                    engine / "model_utils.py",
                ]
            },
        ),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
