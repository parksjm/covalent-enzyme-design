"""Record isolated upstream runtime import and supported CLI evidence."""
import hashlib
import importlib.metadata as metadata
import json
from pathlib import Path
import subprocess
import sys

import boltz
import torch

root = Path(__file__).parent
help_text = (root / "predict_help.txt").read_text()
flags = ["--write_full_pae", "--no_kernels", "--use_potentials", "--step_scale", "--use_msa_server"]
assert all(flag in help_text for flag in flags), "Required native flags missing"
dist = metadata.distribution("boltz")
assert dist.read_text("direct_url.json") is None, "Unexpected direct source installation"
packages = {item.metadata["Name"]: item.version for item in metadata.distributions()}
source = Path(boltz.__file__).parent
receipt = {
    "status": "ready",
    "python": sys.executable,
    "boltz_cli": str(root / ".venv/bin/boltz"),
    "origin": "https://pypi.org/project/boltz/2.2.1/",
    "boltz": metadata.version("boltz"),
    "torch": torch.__version__,
    "cuda_runtime": torch.version.cuda,
    "cuda_available": torch.cuda.is_available(),
    "required_flags": flags,
    "package_versions": packages,
    "source_hashes": {str(p.relative_to(source)): hashlib.sha256(p.read_bytes()).hexdigest() for p in source.rglob("*.py")},
    "lock_sha256": hashlib.sha256((root / "uv.lock").read_bytes()).hexdigest(),
    "scientific_acceptance": "Not assessed; installation and CLI import verification only",
}
(root / "runtime_ready.json").write_text(json.dumps(receipt, indent=2) + "\n")
