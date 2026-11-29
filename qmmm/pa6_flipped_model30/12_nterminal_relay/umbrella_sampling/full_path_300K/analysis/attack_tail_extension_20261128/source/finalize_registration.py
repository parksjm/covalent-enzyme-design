"""Freeze explicit prepared manifest identities after native preparation."""

import json
from tail_collect import WORK
from nyl12_covalent.relay_pooled_sources import BASE
from nyl12_covalent.relay_umbrella_analysis_io import digest


def main() -> None:
    """Freeze native cohort hashes and complete isolated analysis source hashes."""
    config = {}
    plan = json.loads((WORK / "cohort_plan.json").read_text())
    config["new_cohorts"] = plan["new_cohorts"]
    cohorts = [
        ("boundary_prepared", "activation_support_boundary_20261128/prepared.json")
    ]
    cohorts += [(c["key"], c["relative_prepared"]) for c in plan["new_cohorts"]]
    for key, relative in cohorts:
        path = BASE / relative
        data = json.loads(path.read_text())
        config[key] = str(path)
        config[key + "_sha256"] = digest(path)
        config[key + "_histories"] = len(data["windows"])
    config.update(
        discard_once_production_ps=5,
        checkpoints_ps=[10, 15, 20, 25, 30],
        native_changes=False,
        sampling_converged=False,
    )
    target = WORK / "registration.json"
    with target.open("x") as handle:
        handle.write(json.dumps(config, indent=2) + "\n")
    paths = sorted(
        p for p in (WORK / "source").rglob("*.py") if "__pycache__" not in p.parts
    )
    paths.append(target)
    with (WORK / "source_manifest.json").open("x") as handle:
        handle.write(json.dumps({str(p): digest(p) for p in paths}, indent=2) + "\n")


if __name__ == "__main__":
    main()
