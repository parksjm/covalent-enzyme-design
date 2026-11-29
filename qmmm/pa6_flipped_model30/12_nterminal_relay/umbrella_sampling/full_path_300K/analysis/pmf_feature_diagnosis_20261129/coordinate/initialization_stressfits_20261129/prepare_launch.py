"""Pin immutable inputs and prepare an explicit reviewed tmux launch command."""

from __future__ import annotations

import hashlib
from importlib.metadata import version
import json
import logging
from pathlib import Path
import shlex
import sys

HERE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
FROZEN = HERE.parents[2] / "refresh_20261129"


def main() -> None:
    """Prepare reproducible source hashes, specifications and launcher scripts."""
    manifest_path = HERE / "source_manifest.json"
    if manifest_path.exists():
        raise FileExistsError("Do not overwrite an existing pinned attempt")
    files = [
        FROZEN / name
        for name in [
            "weights.npz",
            "dataset.npz",
            "sources.json",
            "analysis_request.json",
            "point.json",
        ]
    ]
    files += [
        HERE.parent / "projected_frames.npz",
        HERE.parent / "geometry.py",
        HERE.parents[1] / "sampling/chemical_masks.npz",
        HERE.parents[1] / "sampling/same_bias_pairs.json",
    ]
    files += list(HERE.glob("*.py")) + list(
        (FROZEN / "source/nyl12_covalent").rglob("*.py")
    )
    manifest = {
        str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in files
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    specification = {
        "frozen_before_execution": True,
        "cases": {
            "drop_original_starts": [
                "geranium_mixing6/A026_original",
                "geranium_mixing6/A028_original",
            ],
            "drop_late_starts": [
                "geranium_mixing6/A026_late",
                "geranium_mixing6/A028_late",
            ],
            "trim_main_first35ps": [
                "main57/activation_full_026",
                "main57/activation_full_028",
            ],
        },
        "trim": "600 retained frames5.05..35.00ps from each of the two main histories; both retain1300 frames35.05..100ps; all other observations untouched",
        "estimator": "Existing frozen relay_pooled_estimator.fit_logweights, robust global MBAR; native cross_bias_energies on every retained state/frame; positive-count states only; no invented zero-count overlap row",
        "projection": "Previously computed exact hard and fixed153-node/lambda56.36835607868901 BGP values for same frozen observations; unchanged bins/references; no refit of coordinates",
        "physical_marginal": "Fixedqacyl0.10A bins−3..2.2; shared contact/proton ES reference mass recomputed within each global fit",
        "scope": "Exactly3 serial fullMBAR refits; initialization/transient diagnostic, never choose best case, no primaryreplacement/no MD/no CI",
        "interpretation": "Observed one-way20/35ps qdel changes cannot justify equilibrium autocorrelation times or stationary block uncertainty",
        "python": str(ROOT / ".venv/bin/python"),
        "versions": {
            "python": sys.version,
            "numpy": version("numpy"),
            "scipy": version("scipy"),
            "pymbar": version("pymbar"),
        },
        "environment": {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
        },
    }
    (HERE / "specification.json").write_text(json.dumps(specification, indent=2) + "\n")
    python = ROOT / ".venv/bin/python"
    execute = HERE / "execute_stressfits.sh"
    execute.write_text(
        "#!/bin/bash\nset -euo pipefail\n"
        + shlex.join(
            [
                str(python),
                "-m",
                "coverage",
                "run",
                f"--data-file={HERE}/.coverage.execution",
                f"--include={HERE}/run_stressfits.py",
                str(HERE / "run_stressfits.py"),
            ]
        )
        + "\n"
        + shlex.join(
            [
                str(python),
                "-m",
                "coverage",
                "json",
                f"--data-file={HERE}/.coverage.execution",
                "-o",
                str(HERE / "coverage_execution.json"),
            ]
        )
        + "\n"
    )
    argv = [
        str(python),
        str(ROOT / "scripts/run_nyl12_job.py"),
        "launch",
        "--session",
        "relay_initialization_stressfits_20261129",
        "--output-dir",
        str(HERE / "job"),
        "--cwd",
        str(HERE),
    ]
    for item in [manifest_path, HERE / "specification.json", execute]:
        argv.extend(["--input", str(item)])
    env = {
        **specification["environment"],
        "PYTHONPATH": ":".join([str(FROZEN / "source"), str(HERE.parent), str(HERE)]),
    }
    for key, value in env.items():
        argv.extend(["--env", key + "=" + value])
    argv.extend(["--", "/usr/bin/nice", "-n", "19", "/bin/bash", str(execute)])
    (HERE / "launch_command.json").write_text(json.dumps(argv, indent=2) + "\n")
    (HERE / "launch_stressfits.sh").write_text(
        "#!/bin/bash\nset -euo pipefail\nexport PYTHONPATH="
        + shlex.quote(str(ROOT / "src"))
        + "\nexec "
        + shlex.join(argv)
        + "\n"
    )
    logging.info(
        "Prepared three predeclared serial fits; source hashes pinned. Launch script:%s",
        HERE / "launch_stressfits.sh",
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
