"""Check actual feature-loader wiring and exact tensor hashes with bounded fixtures."""

import hashlib
import importlib.util
from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest


def test_native_feature_loader_uses_declared_processed_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    spec = importlib.util.spec_from_file_location(
        "compare_fixture", Path(__file__).with_name("compare_features.py")
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    events = []
    values = np.asarray([[1, 2], [3, 4]], dtype=np.int64)

    class Tensor:
        """Minimal exact CPU tensor contract for hashing."""

        shape = values.shape
        dtype = "torch.int64"

        def cpu(self) -> "Tensor":
            return self

        def numpy(self) -> np.ndarray:
            return values

    fake_torch = ModuleType("torch")
    fake_torch.Tensor = Tensor
    fake_torch.set_num_threads = lambda count: events.append(("threads", count))
    lightning = ModuleType("pytorch_lightning")
    lightning.seed_everything = lambda seed: events.append(("seed", seed))
    data_types = ModuleType("boltz.data.types")
    data_types.Manifest = SimpleNamespace(load=lambda path: ("manifest", path))

    class DataModule:
        """Record all native input directories and provide one tensor."""

        def __init__(self, **kwargs: object) -> None:
            events.append(("kwargs", kwargs))

        def predict_dataloader(self) -> object:
            return SimpleNamespace(
                dataset=[{"msa": Tensor(), "metadata": "not a tensor"}]
            )

    inference = ModuleType("boltz.data.module.inferencev2")
    inference.Boltz2InferenceDataModule = DataModule
    for name, value in [
        ("torch", fake_torch),
        ("pytorch_lightning", lightning),
        ("boltz.data.types", data_types),
        ("boltz.data.module.inferencev2", inference),
    ]:
        monkeypatch.setitem(sys.modules, name, value)
    result = module.feature_hashes(tmp_path, 2026112801)
    assert result == {
        "msa": {
            "shape": [2, 2],
            "dtype": "torch.int64",
            "sha256": hashlib.sha256(values.tobytes()).hexdigest(),
        }
    }
    kwargs = next(event[1] for event in events if event[0] == "kwargs")
    assert kwargs["target_dir"] == tmp_path / "structures"
    assert kwargs["msa_dir"] == tmp_path / "msa"
    assert kwargs["extra_mols_dir"] == tmp_path / "mols"
    assert kwargs["num_workers"] == 0
    assert ("threads", 1) in events and ("seed", 2026112801) in events
