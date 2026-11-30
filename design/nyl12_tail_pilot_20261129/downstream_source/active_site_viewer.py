"""Portable four-site viewer using the established protein-only camera axes."""

from __future__ import annotations

from pathlib import Path


def write_active_site_loader(output: Path, models: list[tuple[str, str]]) -> None:
    """Write relative loader opening first relaxed WT with other objects disabled.

    Args:
        output: Directory containing the portable native/biological model payload.
        models: Relative model filenames paired with unique PyMOL object names.
    """
    script = '''"""Portable inspection; protein-based camera, no minimization."""
from pathlib import Path
import sys
import numpy as np
from pymol import cmd
HERE = Path(sys._getframe().f_code.co_filename).resolve().parent
MODELS = __MODELS__
cmd.reinitialize()
cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("valence", 0)
cmd.set("stick_radius", 0.2)
cmd.set("label_color", "black")
for relative, name in MODELS:
    cmd.load(str(HERE / relative), name)
cmd.hide("everything", "all")
cmd.disable("all")
for relative, name in MODELS:
    cmd.show("cartoon", name)
    cmd.color("cyan", name)
    beta_thr = 233 if "biological" in name else 1
    beta_asp = (272, 274) if "biological" in name else (40, 42)
    pocket = (f"{name} and ((chain A+B+C+D and resi 113+186) or "
              f"(chain E+F+G+H and resi {beta_thr}+{beta_asp[0]}+{beta_asp[1]}) or chain I+J+K+L)")
    cmd.show("sticks", pocket)
    cmd.color("orange", f"{name} and chain I+J+K+L and elem C")
    cmd.color("blue", f"{name} and elem N")
    cmd.color("red", f"{name} and elem O")
    cmd.color("yellow", f"{name} and elem S")
    for alpha, beta, ligand in zip("ABCD", "EFGH", "IJKL"):
        # Same qualified protein-only axes as control_pymol.write_views.
        phe = np.array(cmd.get_atom_coords(f"{name} and chain {alpha} and resi 113 and name CA"))
        asn = np.array(cmd.get_atom_coords(f"{name} and chain {alpha} and resi 186 and name CG"))
        thr = np.array(cmd.get_atom_coords(f"{name} and chain {beta} and resi {beta_thr} and name N"))
        y = (phe + asn) / 2 - thr
        y /= np.linalg.norm(y)
        x = asn - phe
        x -= np.dot(x, y) * y
        x /= np.linalg.norm(x)
        z = np.cross(x, y)
        cmd.disable("all")
        cmd.enable(name)
        site = (f"{name} and ((chain {alpha} and resi 113+186) or "
                f"(chain {beta} and resi {beta_thr}+{beta_asp[0]}+{beta_asp[1]}) or chain {ligand})")
        cmd.zoom(site, 6)
        view = list(cmd.get_view())
        view[:9] = np.column_stack((x, y, z)).ravel().tolist()
        cmd.set_view(view)
        cmd.scene(f"{name}_{alpha}{beta}", "store")
preferred = [name for _, name in MODELS if name.startswith("WT_") and name.endswith("_after_biological")]
initial = preferred[0] if preferred else None
if initial is not None:
    cmd.scene(f"{initial}_AE", "recall")
    cmd.disable("all")
    cmd.enable(initial)
'''.replace("__MODELS__", repr(models))
    (output / "inspect_all_models.py").write_text(script)
    (output / "inspect_all_models.pml").write_text("run inspect_all_models.py\n")
