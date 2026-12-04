"""Load the portable package in PyMOL, preserving canonical identity and cleavage."""

from pathlib import Path
import json
import logging
import sys
import numpy as np
from pymol import cmd, util

HERE = Path(sys._getframe().f_code.co_filename).resolve().parent
MODELS = json.loads((HERE / "models.json").read_text())["models"]
REFERENCE = next(m["object"] for m in MODELS if m["group"] == "WT_controls")
cmd.bg_color("white")
cmd.set("valence", 0)
cmd.set("stick_radius", 0.16)
cmd.set("label_color", "black")
cmd.select("mutation_sites", "none", enable=0)
for model in MODELS:
    name = model["object"]
    logging.getLogger(__name__).info("Loading %s", name)
    cmd.delete(name)
    cmd.load(str(HERE / model["pdb"]), name)
    # Mature halves share a canonical ID but remain separate physical segments.
    for chain in "ABCD":
        cmd.unbond(
            f"{name} and chain {chain} and resi 232 and name C",
            f"{name} and chain {chain} and resi 233 and name N",
        )
    mobile = f"{name} and chain A+B+C+D and name CA"
    atoms = cmd.get_model(mobile).atom
    if name == REFERENCE:
        reference_atoms = atoms
    else:
        # Canonical C-alpha identity handles alignment and sequence comparison
        # independently of substitutions and the maturation break.
        fixed = f"{REFERENCE} and chain A+B+C+D and name CA"
        mobile_keys = [(a.chain, a.resi, a.name) for a in atoms]
        reference_keys = [(a.chain, a.resi, a.name) for a in reference_atoms]
        if len(mobile_keys) != 1312 or mobile_keys != reference_keys:
            raise ValueError(f"{name}: canonical C-alpha identities differ from WT")
        cmd.fit(mobile, fixed, matchmaker=-1, cycles=0, quiet=1)
        changed = [
            str(a.index) for a, wt in zip(atoms, reference_atoms) if a.resn != wt.resn
        ]
        if changed:
            cmd.select(
                "mutation_sites",
                f"byres ({name} and index {'+'.join(changed)})",
                merge=1,
                enable=0,
            )
    cmd.hide("everything", name)
    cmd.show(
        "sticks", f"{name} and ((chain A+B+C+D and resi 113+186+233) or chain I+J+K+L)"
    )
    for chain, color in zip("ABCD", ("cyan", "green", "magenta", "yellow")):
        cmd.color(color, f"{name} and chain {chain}")
    cmd.color("orange", f"{name} and chain I+J+K+L")
    util.cnc(name)
    cmd.group(model["group"], name)
    cmd.disable(name)
cmd.enable(REFERENCE)
cmd.disable("mutation_sites")
# Protein landmarks define the PI's shared Thr-down, Phe-left, Asn-right camera.
phe = np.array(cmd.get_atom_coords(f"{REFERENCE} and chain A and resi 113 and name CA"))
asn = np.array(cmd.get_atom_coords(f"{REFERENCE} and chain A and resi 186 and name CG"))
thr = np.array(cmd.get_atom_coords(f"{REFERENCE} and chain A and resi 233 and name N"))
y = (phe + asn) / 2 - thr
y /= np.linalg.norm(y)
x = asn - phe
x -= np.dot(x, y) * y
x /= np.linalg.norm(x)
z = np.cross(x, y)
cmd.orient(f"{REFERENCE} and chain A and resi 113+186+233")
cmd.zoom(f"{REFERENCE} and ((chain A and resi 113+186+233) or chain I)", 5)
view = list(cmd.get_view())
view[:9] = np.column_stack((x, y, z)).ravel().tolist()
cmd.set_view(view)
cmd.deselect()
