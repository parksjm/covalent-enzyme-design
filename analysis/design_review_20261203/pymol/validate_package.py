"""Validate the actual PyMOL loader and molecular display semantics."""

from __future__ import annotations

import contextlib
import io
import json
import logging
import os
from pathlib import Path

import numpy as np
import pymol


def main() -> None:
    """Check all loaded objects, canonical atoms, bonds, colors and camera."""
    root = Path(__file__).resolve().parent
    logging.basicConfig(
        filename=str(root / "pymol_progress.log"), level=logging.INFO, force=True
    )
    metadata = json.loads((root / "models.json").read_text())
    console = io.StringIO()
    results = []
    os.chdir("/tmp")
    pymol.finish_launching(["pymol", "-cq"])
    with contextlib.redirect_stdout(console):
        cmd = pymol.cmd
        cmd.run(str(root / "view_all.py"))
        logging.info("All viewer models loaded")
        reference = next(
            m["object"] for m in metadata["models"] if m["group"] == "WT_controls"
        )
        for model in metadata["models"]:
            name = model["object"]
            logging.info("Validating %s", name)
            assert cmd.count_atoms(f"{name} and name CA and polymer.protein") == 1312
            assert cmd.count_atoms(f"{name} and chain I+J+K+L") == 132
            assert cmd.count_atoms(f"{name} and rep cartoon") == 0
            assert (
                cmd.count_atoms(
                    f"{name} and resi 113+186+233 and name CA and rep sticks"
                )
                == 12
            )
            atom_model = cmd.get_model(name)
            cross_breaks = []
            for bond in atom_model.bond:
                a, b = [atom_model.atom[i] for i in bond.index]
                if a.chain == b.chain and {a.resi, b.resi} == {"232", "233"}:
                    cross_breaks.append((a.name, b.name))
            assert not cross_breaks, (name, cross_breaks)
            for chain, color in zip(
                "ABCD", ("cyan", "green", "magenta", "yellow"), strict=True
            ):
                colors = []
                cmd.iterate(
                    f"{name} and chain {chain} and resi 113 and name CA",
                    "colors.append(color)",
                    space={"colors": colors},
                )
                assert colors == [cmd.get_color_index(color)]
            oxygen_colors = []
            cmd.iterate(
                f"{name} and chain A and resi 113 and name O",
                "colors.append(color)",
                space={"colors": oxygen_colors},
            )
            assert oxygen_colors == [cmd.get_color_index("oxygen")]
            results.append(
                dict(
                    object=name,
                    CA_atoms=1312,
                    ligand_atoms=132,
                    maturation_cross_bonds=0,
                    identity_fit_RMSD_A=cmd.rms_cur(
                        f"{name} and name CA and chain A+B+C+D",
                        f"{reference} and name CA and chain A+B+C+D",
                        matchmaker=-1,
                        quiet=1,
                    ),
                )
            )
        rotation = np.array(cmd.get_view()[:9]).reshape(3, 3)
        assert np.isclose(np.linalg.det(rotation), 1, atol=1e-6)
        report = dict(
            accepted=True,
            pymol_version=cmd.get_version()[0],
            loaded_models=len(results),
            checks=results,
            rotation_determinant=float(np.linalg.det(rotation)),
            coordinate_transformation="rigid display fit only",
            relative_loader_from_external_cwd=True,
        )
    (root / "pymol_validation_console.log").write_text(console.getvalue())
    (root / "pymol_validation.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
