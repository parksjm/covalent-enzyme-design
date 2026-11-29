"""Compare actual native tensors from existing processed outputs, without mutation."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import torch
from boltz.data.module.inferencev2 import Boltz2InferenceDataModule, load_input
from boltz.data.tokenize.boltz2 import Boltz2Tokenizer
from boltz.data.types import Manifest
from pytorch_lightning import seed_everything

ROOT = Path(__file__).resolve().parent


def main() -> None:
    """Record native identity tensors and deterministic content hashes per WT case."""
    torch.set_num_threads(2)
    output = []
    reports = json.loads((ROOT / "assembly_summary.json").read_text())
    for report in reports:
        if not report["case"].startswith("WT"):
            continue
        case = report["case"]
        target = Path(report["source"]).parents[2] / "processed"
        manifest = Manifest.load(target / "manifest.json")
        record = manifest.records[0]
        seed_everything(int(case.split("_")[-1]))
        data = load_input(
            record,
            target / "structures",
            target / "msa",
            target / "constraints",
            target / "templates",
            target / "mols",
        )
        tokenized = Boltz2Tokenizer().tokenize(data)
        module = Boltz2InferenceDataModule(
            manifest=manifest,
            target_dir=target / "structures",
            msa_dir=target / "msa",
            mol_dir=Path("/data/jpc/code/boltz/mols"),
            num_workers=0,
            constraints_dir=target / "constraints",
            template_dir=target / "templates",
            extra_mols_dir=target / "mols",
        )
        features = module.predict_dataloader().dataset[0]
        selected = [
            "asym_id",
            "entity_id",
            "sym_id",
            "mol_type",
            "residue_index",
            "token_index",
            "ref_space_uid",
            "symmetric_chain_index",
            "connected_chain_index",
            "msa",
            "msa_paired",
            "msa_mask",
        ]
        summary = {}
        for key in selected:
            if key in features:
                array = features[key].cpu().numpy()
                summary[key] = dict(
                    shape=list(array.shape),
                    dtype=str(array.dtype),
                    sha256=hashlib.sha256(array.tobytes()).hexdigest(),
                )
                if array.size < 5000 and key not in ["msa_mask", "msa_paired"]:
                    summary[key]["values"] = array.tolist()
        chains = [
            {
                k: c[k].item() if isinstance(c[k], np.generic) else c[k]
                for k in data.structure.chains.dtype.names
            }
            for c in data.structure.chains
        ]
        output.append(
            dict(
                case=case,
                chains=chains,
                tensors=summary,
                token_fields=list(tokenized.tokens.dtype.names),
            )
        )
    (ROOT / "native_features.json").write_text(json.dumps(output, indent=2) + "\n")
    baseline = output[0]["tensors"]
    for item in output:
        print(
            item["case"],
            {
                k: v["sha256"] == baseline[k]["sha256"]
                for k, v in item["tensors"].items()
            },
        )


if __name__ == "__main__":
    main()
