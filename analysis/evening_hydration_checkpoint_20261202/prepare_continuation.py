"""Freeze a separate unchanged-method hydration continuation release."""

from pathlib import Path
import hashlib
import json
import re
import shutil
import sys

BASE = Path(
    "/data/jpc/projects/covalent-enzyme-design/qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_product_pair_20261202"
)
old = BASE / "attempt05"
new = BASE / "attempt06"
if new.exists():
    raise FileExistsError(new)
new.mkdir()
for name in ("source", "states"):
    shutil.copytree(old / name, new / name, symlinks=True)
for name in ("record_agent_action.py", "run_nyl12_job.py"):
    shutil.copy2(old / name, new / name)
shutil.copy2(Path(sys.argv[1]), new / "continue_hydration.py")
shutil.copy2(old / "manifest.json", new / "parent_manifest.json")
manifest = json.loads((old / "manifest.json").read_text())
all_seeds = set()
for state in ("retained", "removed"):
    for replica in (1, 2):
        name = f"{state}_seed{replica:02d}"
        branch = new / name
        branch.mkdir()
        cfg = json.loads((old / name / "config.json").read_text())
        cfg.update(
            preparation_mode="accepted_25ps_continuation",
            continuation_parent=str(old),
            max_wall_hours=48,
            production_ps=25,
            parent_accepted_production_ps=25,
        )
        cfg.pop("authorized_deadline_epoch", None)
        cfg["stage_seeds"] = {}
        cfg["stage_input_files"] = {}
        for index in range(1, 6):
            stage = f"production_{index:02d}"
            # A separate stable namespace; pairing is deliberate across chemical states.
            seed = 120206000 + replica * 100 + index
            cfg["stage_seeds"][stage] = seed
            cfg["stage_input_files"][stage] = f"{stage}.mdin"
            source = (old / name / f"{stage}.mdin").read_text()
            updated, count = re.subn(r"\big\s*=\s*\d+", f"ig={seed}", source)
            if count != 1:
                raise ValueError("Ambiguous native seed")
            if re.sub(r"\big\s*=\s*\d+", "ig=SEED", source) != re.sub(
                r"\big\s*=\s*\d+", "ig=SEED", updated
            ):
                raise ValueError("Scientific native input changed beyond seed")
            (branch / f"{stage}.mdin").write_text(updated)
            all_seeds.add(seed)
        (branch / "config.json").write_text(json.dumps(cfg, indent=2) + "\n")
if len(all_seeds) != 10:
    raise ValueError("Stage seed collision")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


manifest.update(
    scope="PI-authorized bounded matched +25ps continuation from accepted attempt05 25ps; all waters MM",
    parent_attempt=str(old),
    source_sha256={
        str(p.relative_to(new)): digest(p) for p in (new / "source").rglob("*.py")
    },
    input_sha256={
        str(p.relative_to(new)): digest(p)
        for p in new.rglob("*")
        if p.is_file() and "source" not in p.relative_to(new).parts
    },
)
(new / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(new)
