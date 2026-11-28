"""Prepare exact original80ps and configurable supplemental discard diagnostics."""

from __future__ import annotations
import csv
import json
from pathlib import Path
import numpy as np
from nyl12_covalent.relay_pooled_sources import BASE, OLD, NEW, load_cohort
from nyl12_covalent.relay_final_sources import MIXING
from nyl12_covalent.reaction_distance_stats import extract_row, sha256

WORK = Path(__file__).resolve().parent.parent
SOURCE = (
    BASE
    / "analysis/main100_continuation_20261127/current_ext100/checkpoint_062_main80ps_supplement43"
)
KEYS = ("q_acyl_A", "q_act_A", "q_del_A")
OWNERS = ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")


def save(path: Path, data: object) -> None:
    """Write strict, reviewable provenance JSON."""
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def native_rows(group: dict) -> list[dict]:
    """Extract every selected row with unchanged direct-CV identity checks."""
    result = []
    cache = {}
    for state in group["states"]:
        samples = [
            s
            for s in group["samples"]
            if Path(s["receipt"]).parent.parent.name == state["window"]
        ]
        for sample in samples:
            receipt = sample["receipt"]
            if receipt not in cache:
                record = json.loads(Path(receipt).read_text())
                path = Path(receipt).parent / record["csv_file"]
                if sha256(path) != record["csv_sha256"]:
                    raise ValueError("Changed native source")
                with path.open() as handle:
                    cache[receipt] = list(csv.DictReader(handle))
            raw = cache[receipt][sample["source_frame1based"] - 1]
            direct = extract_row(raw)
            result.append(
                {
                    "state_id": state["state_id"],
                    **{k: float(raw[k]) for k in KEYS},
                    **{k: direct[k] for k in OWNERS},
                    "native_time_ps": float(raw["time_ps"]),
                }
            )
    np.testing.assert_allclose(
        np.asarray([[r[k] for k in KEYS] for r in result]),
        group["q"],
        atol=1e-12,
        rtol=0,
    )
    return result


def write_fit(name: str, groups: list[dict], rows: list[dict], reference: dict) -> None:
    """Write fixed-horizon full-data inputs without pooling history identities."""
    folder = WORK / name
    folder.mkdir()
    states = [s for g in groups for s in g["states"]]
    counts = np.concatenate([g["counts"] for g in groups])
    q = np.concatenate([g["q"] for g in groups])
    if len({s["state_id"] for s in states}) != len(states):
        raise ValueError("Duplicate trajectory identity")
    np.testing.assert_allclose(
        q, np.asarray([[r[k] for k in KEYS] for r in rows]), atol=1e-12, rtol=0
    )
    np.savez_compressed(
        folder / "input.npz",
        q=q,
        counts=counts,
        **{k: np.asarray([r[k] for r in rows]) for k in OWNERS},
    )
    save(
        folder / "sources.json",
        dict(
            states=states,
            proofs=[p for g in groups for p in g["proofs"]],
            config=reference,
            main_horizon_ps=80,
            main_discard_ps=5,
            supplement_discard_ps=0,
            new_boundary_horizon_ps=5 if name == "C" else None,
            bootstrap_eligible=False,
            diagnostic_only=True,
            scope="Discard sensitivity; production follows actualequilibration; stationarity and convergence unproven",
        ),
    )
    with (folder / "rows.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Reuse exact main57 observations and revalidate all supplemental native blocks."""
    original = json.loads((SOURCE / "sources.json").read_text())
    cached = np.load(SOURCE / "weights.npz")
    if list(cached["counts"][:57]) != [1500] * 57:
        raise ValueError("Original80ps main count changed")
    original_states = original["states"][:57]
    if any(
        s["production_horizon_ps"] != 80 or s["discard_once_ps"] != 5
        for s in original_states
    ):
        raise ValueError("Original80ps protocol changed")
    ids = {s["state_id"] for s in original_states}
    mainproof = [p for p in original["proofs"] if p["state_id"] in ids]
    for proof in mainproof:
        if sha256(Path(proof["path"])) != proof["receipt_sha256"]:
            raise ValueError("Original receipt changed")
        for path, digest in proof["source_sha256"].items():
            if sha256(Path(path)) != digest:
                raise ValueError("Original native source changed")
    main = dict(
        states=original_states,
        counts=cached["counts"][:57],
        q=cached["q"][:85500],
        proofs=mainproof,
    )
    parent = BASE / "analysis/support_refresh_20261128_evening"
    with (parent / "retained_rows.csv").open() as handle:
        retained = list(csv.DictReader(handle))[:85500]
    mainrows = [
        {
            "state_id": r["state_id"],
            **{k: float(r[k]) for k in KEYS},
            **{k: int(float(r[k])) for k in OWNERS},
            "native_time_ps": float(r["time_ps"]),
        }
        for r in retained
    ]
    groups = [main]
    rows = list(mainrows)
    for prepared, horizon, group, count in (
        (OLD, 30, "old_targets4", 4),
        (NEW, 15, "activation_grid33", 33),
        (MIXING, 30, "geranium_mixing6", 6),
    ):
        data = load_cohort(
            prepared, horizon, original["config"], group, count, discard_ps=0
        )
        if data is None:
            raise ValueError("Required frozen supplement missing")
        groups.append(data)
        rows.extend(native_rows(data))
    if [s["state_id"] for g in groups for s in g["states"]] != [
        s["state_id"] for s in original["states"]
    ]:
        raise ValueError("B state order differs from A")
    write_fit("B", groups, rows, original["config"])
    new = load_cohort(
        BASE / "activation_support_boundary_20261128/prepared.json",
        5,
        original["config"],
        "reactant_boundary6",
        6,
        discard_ps=0,
    )
    if new is None:
        raise ValueError("Required first5ps new boundary data missing")
    write_fit("C", groups + [new], rows + native_rows(new), original["config"])
    save(
        WORK / "input_acceptance.json",
        dict(
            A_frames=97100,
            B_frames=101400,
            C_frames=102000,
            main_frames=85500,
            main80ps_5ps_discard=True,
            supplements0ps_discard=True,
            new6_exact5ps=True,
            native_parity_validated=True,
            source=str(SOURCE),
            sources_sha256=sha256(SOURCE / "sources.json"),
            weights_sha256=sha256(SOURCE / "weights.npz"),
            sampling_converged=False,
        ),
    )


if __name__ == "__main__":
    main()
