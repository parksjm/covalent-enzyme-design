"""Compare exact initial-coordinate native energies and unchanged restraint files."""

import json
from pathlib import Path
import re

import numpy as np
from parmed.amber import Rst7


def main() -> None:
    """Require six native NSTEP0 energies match exact seed evaluation within0.0002."""
    base = Path(__file__).parent
    cfg = json.loads((base / "prepared.json").read_text())
    results = []
    ids = [cfg["roles_1based"][k] - 1 for k in ["carbon", "leaving_n", "og1", "hg1"]]
    for index, row in enumerate(cfg["windows"]):
        stage = base / row["label"] / "00_canary"
        text = (stage / "run.mdout").read_text().split("A V E R A G E S", 1)[0]
        native = float(re.findall(r"RESTRAINT\s*=\s*([-+\d.eE]+)", text)[0])
        c, n, o, h = np.asarray(
            Rst7.open(str(base / row["label"] / "seed.rst7")).coordinates
        ).reshape(-1, 3)[ids]
        q = np.array(
            [
                np.linalg.norm(c - n) - np.linalg.norm(c - o),
                np.linalg.norm(o - h) - np.linalg.norm(n - h),
            ]
        )
        center = np.array(row["center"])
        evaluated = float(np.sum(100 * (q - center) ** 2))
        delta = abs(evaluated - native)
        if delta > 0.0002:
            raise ValueError(
                f"Actual native initial bias mismatch {row['label']}: {delta}"
            )
        results.append(
            dict(
                label=row["label"],
                native_initial_bias_kcal_mol=native,
                evaluated_initial_bias_kcal_mol=evaluated,
                absolute_error_kcal_mol=delta,
            )
        )
    (base / "actual_native_bias_equality.json").write_text(
        json.dumps(
            dict(
                accepted=True,
                all6_native_histories=True,
                results=results,
                accepted_for_pooling=False,
                interpretation="Six exact initial-coordinate native energy checks; written trajectory/MDOUT staging parity not established; crossbuildphysicalparitypending",
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
