"""Audit accepted native DIRECT sources for opposite-owner initialization."""

import ast
import csv
import json
from pathlib import Path

ROOT = Path("/data/jpc/covalent-enzyme-design")
PARENT = (
    ROOT
    / "qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/umbrella_sampling"
)


def main() -> None:
    """Select nearest accepted native source per owner and target center."""
    cfg = json.loads((PARENT / "prepared.json").read_text())
    candidates = []
    for number in range(20, 35):
        for stage in sorted((PARENT / f"window_{number:03d}").glob("03_production*")):
            if not (stage / "acceptance.json").is_file():
                continue
            path = stage / "observables/observables.csv"
            if not path.is_file():
                continue
            with path.open() as stream:
                reader = csv.DictReader(stream)
                if "hydrogen_owner_distances_A" not in reader.fieldnames:
                    continue
                for row in reader:
                    owner = int(row["hg1_owner"])
                    if owner in [13916, 13905, 19929]:
                        distances = json.loads(row["hydrogen_owners"])
                        distance = distances["13917"]["distance_A"]
                        heavy_distances = sorted(
                            ast.literal_eval(row["hydrogen_owner_distances_A"])[
                                13917
                            ].values()
                        )
                        if distance <= 1.15 and heavy_distances[1] > 1.30:
                            candidates.append((stage, row))
    selected = []
    for target in [26, 27]:
        window = cfg["windows"][target - 1]
        center = [window["q_acyl_center"], window["q_h_center"]]
        for owner, name in [(13916, "OG"), (19929, "Nleave"), (13905, "Nalpha")]:
            available = [(s, r) for s, r in candidates if int(r["hg1_owner"]) == owner]
            stage, row = min(
                available,
                key=lambda sr: sum(
                    (float(sr[1][key]) - c) ** 2
                    for key, c in zip(["q_acyl", "q_h"], center)
                ),
            )
            selected.append(
                dict(
                    label=f"pair{target}_{name}",
                    target=target,
                    owner=owner,
                    center=center,
                    stage=str(stage),
                    frame=int(row["frame"]),
                    source_observables=row,
                )
            )
    output = Path(__file__).parent / "source_audit.json"
    output.write_text(json.dumps(selected, indent=2) + "\n")
    for row in selected:
        obs = row["source_observables"]
        print(
            row["label"],
            row["stage"].split("/")[-2:],
            row["frame"],
            [
                round(float(obs[k]), 4)
                for k in ["q_acyl", "q_h", "r_og1_hg1", "r_nleave_hg1"]
            ],
            row["owner"],
        )


if __name__ == "__main__":
    main()
