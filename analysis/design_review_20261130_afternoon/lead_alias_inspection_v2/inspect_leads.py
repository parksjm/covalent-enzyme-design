"""Inspect accepted WT/d11/d28 Amber endpoints using a shared protein camera."""

import json
import sys
from pathlib import Path

import numpy as np
from pymol import cmd


def main() -> None:
    """Load portable biological models and store matched active-site scenes."""
    here = Path(sys._getframe().f_code.co_filename).resolve().parent
    records = json.loads((here / "aliases_and_paths.json").read_text())["structures"]
    cmd.bg_color("white")
    cmd.set("valence", 0)
    cmd.set("stick_radius", 0.2)
    cmd.set("label_color", "black")
    cmd.set("label_size", 22)
    cmd.set("label_position", (1.5, 1.5, 0))
    reference = records[0]["object_name"]
    for record in records:
        name = record["object_name"]
        cmd.load(str(here / record["portable_pdb"]), name)
        if name != reference:
            core = "chain A+B+C+D and name CA and not resi 113+186"
            cmd.align(f"{name} and {core}", f"{reference} and {core}", cycles=0)
        cmd.hide("everything", name)
        cmd.hide("cartoon", name)
        cmd.color("cyan", name)
        pocket = (
            f"{name} and ((chain A and resi 113+186) or "
            "(chain E and resi 233+272+274) or chain I)"
        )
        cmd.show("sticks", pocket)
        cmd.color("orange", f"{name} and chain I+J+K+L and elem C")
        cmd.color("blue", f"{name} and elem N")
        cmd.color("red", f"{name} and elem O")
        cmd.color("white", f"{name} and elem H")
        cmd.color("yellow", f"{name} and elem S")
        for chain, residue, label in (
            ("A", 113, "Phe113"),
            ("A", 186, "Asn186"),
            ("E", 233, "Thr233"),
        ):
            cmd.label(
                f"{name} and chain {chain} and resi {residue} and name CA", repr(label)
            )
    # Protein landmarks only; proper right-handed rotation, held across models.
    phe = np.array(
        cmd.get_atom_coords(f"{reference} and chain A and resi 113 and name CA")
    )
    asn = np.array(
        cmd.get_atom_coords(f"{reference} and chain A and resi 186 and name CG")
    )
    thr = np.array(
        cmd.get_atom_coords(f"{reference} and chain E and resi 233 and name N")
    )
    y_axis = (phe + asn) / 2 - thr
    y_axis /= np.linalg.norm(y_axis)
    x_axis = asn - phe
    x_axis -= np.dot(x_axis, y_axis) * y_axis
    x_axis /= np.linalg.norm(x_axis)
    z_axis = np.cross(x_axis, y_axis)
    cmd.zoom(
        f"{reference} and ((chain A and resi 113+186) or "
        "(chain E and resi 233) or chain I)",
        5,
    )
    view = list(cmd.get_view())
    view[:9] = np.column_stack((x_axis, y_axis, z_axis)).ravel().tolist()
    for record in records:
        name = record["object_name"]
        for other in records:
            cmd.disable(other["object_name"])
        cmd.enable(name)
        cmd.set_view(view)
        cmd.scene(name + "_AE", "store")
    cmd.scene(reference + "_AE", "recall")


main()
