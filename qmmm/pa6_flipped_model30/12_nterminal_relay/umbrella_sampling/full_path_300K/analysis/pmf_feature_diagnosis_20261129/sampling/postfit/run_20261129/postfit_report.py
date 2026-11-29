"""Independent physical-grid and chemical-population reporting for accepted pools."""

from __future__ import annotations

import csv
import itertools
import json
import logging
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from audit import journal
from metrics import chemical_masks, histogram_intersection
from plot_helpers import figures
from nyl12_covalent.relay_umbrella_analysis_io import digest

WORK = Path(__file__).resolve().parent
KT = 0.00198720425864083 * 300


def write(path: Path, data: dict) -> None:
    """Write explicit finite JSON without numerical default substitution."""
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def grid_statistics(
    q: np.ndarray,
    w: np.ndarray,
    component: int,
    edges: tuple[np.ndarray, np.ndarray],
    es_mass: float,
) -> dict:
    """Reuse physical_charts.py cell math and reject any fixed-grid overflow."""
    ex, ey = edges
    ix = np.searchsorted(ex, q[:, 0], side="right") - 1
    iy = np.searchsorted(ey, q[:, component], side="right") - 1
    valid = (ix >= 0) & (ix < len(ex) - 1) & (iy >= 0) & (iy < len(ey) - 1)
    if not valid.all():
        raise ValueError(
            f"Fixed chart{component} overflow: frames={int((~valid).sum())}, "
            f"mass={float(w[~valid].sum())}; register grid extension before reporting; "
            f"observed min/max={q[:, [0, component]].min(axis=0).tolist()}/"
            f"{q[:, [0, component]].max(axis=0).tolist()}"
        )
    if es_mass <= 0 or len(w) != len(q) or not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError("Invalid common ES mass or observation weights")
    shape = (len(ex) - 1, len(ey) - 1)
    flat = ix * (len(ey) - 1) + iy
    mass = np.bincount(flat, weights=w, minlength=np.prod(shape)).reshape(shape)
    square = np.bincount(flat, weights=w**2, minlength=np.prod(shape)).reshape(shape)
    count = np.bincount(flat, minlength=np.prod(shape)).reshape(shape)
    occupied = mass > 0
    ess, fes = np.zeros(shape), np.full(shape, np.nan)
    ess[occupied] = mass[occupied] ** 2 / square[occupied]
    fes[occupied] = -KT * np.log(mass[occupied] / es_mass)
    return dict(
        q_acyl_edges=ex,
        second_edges=ey,
        mass=mass,
        count=count,
        ess=ess,
        free_energy=fes,
        zero_count=count == 0,
        low_ess=occupied & (ess < 20),
    )


def physical_arrays(checkpoint: Path, frozen: Path, distances: Path) -> tuple:
    """Align old distances and hash-validated new native rows with exact pooled q."""
    z = np.load(checkpoint / "weights.npz")
    old = np.load(frozen / "weights.npz")
    if not np.array_equal(z["counts"][:122], old["counts"]):
        raise ValueError("Frozen independent-history counts changed")
    if not np.array_equal(z["q"][: len(old["q"])], old["q"]):
        raise ValueError("Frozen observation prefix changed")
    request = json.loads((checkpoint / "request.json").read_text())
    a = dict(np.load(distances))
    keys = (
        "r_c_n",
        "r_c_og1",
        "r_og1_hg1",
        "r_nleave_hg1",
        "r_nalpha_hg1",
        "hg1_owner",
        "nalpha_h1_owner",
        "nalpha_h2_owner",
    )
    additions, proofs = {k: [] for k in keys}, defaultdict(list)
    for proof in request["new_proofs"]:
        proofs[proof["state_id"]].append(proof)
    new_q = []
    for state in request["new_states"]:
        rows = []
        for proof in proofs[state["state_id"]]:
            path = Path(next(k for k in proof["source_sha256"] if k.endswith(".csv")))
            if digest(path) != proof["source_sha256"][str(path)]:
                raise ValueError("Native source CSV changed after accepted point fit")
            with path.open(newline="") as stream:
                rows.extend(csv.DictReader(stream))
        rows = rows[100:]
        if len(rows) != state["retained_frames"]:
            raise ValueError("New history once-only discard/count mismatch")
        for row in rows:
            new_q.append([float(row[k]) for k in ("q_acyl_A", "q_act_A", "q_del_A")])
            for key in keys:
                value = (
                    (float(row["r_og1_hg1"]) - float(row["q_act_A"]))
                    if key == "r_nalpha_hg1"
                    else float(row[key])
                )
                additions[key].append(value)
    if not np.array_equal(np.array(new_q), z["q"][len(old["q"]) :]):
        raise ValueError(
            "New native observations do not match pooled chronological order"
        )
    return z, {k: np.r_[a[k], additions[k]] for k in keys}, request


def report(checkpoint: Path, config: dict, output: Path) -> None:
    """Report full physical grids, new strata mixing and chemical populations."""
    accepted = json.loads((checkpoint / "acceptance.json").read_text())
    if not accepted["process_complete"] or accepted["new_histories"] != 24:
        raise ValueError("Require accepted full24worker pooled checkpoint")
    output.mkdir(exist_ok=False)
    z, a, request = physical_arrays(
        checkpoint, Path(config["frozen"]), Path(config["distances"])
    )
    q, counts = z["q"], z["counts"]
    if len(counts) != 146 or len(request["new_states"]) != 24 or counts.sum() != len(q):
        raise ValueError("Full146history frame closure failed")
    w = np.exp(z["logweights"] - np.logaddexp.reduce(z["logweights"]))
    masks = chemical_masks(a)
    old_mask = np.load(config["old_masks"])["ES_contact"]
    if not np.array_equal(masks["ES_contact"][: len(old_mask)], old_mask):
        raise ValueError("Common ES definition differs from frozen reference mask")
    es = float(w[masks["ES_contact"]].sum())
    charts = {}
    for name, component, grid_path in config["grids"]:
        grid = np.load(grid_path)
        charts[name] = grid_statistics(
            q, w, component, (grid["q_acyl_edges"], grid["second_edges"]), es
        )
        np.savez_compressed(output / f"physical_{name}.npz", **charts[name])
    offsets = np.r_[0, np.cumsum(counts)]
    windows = []
    for j, state in enumerate(request["new_states"], 122):
        values = q[offsets[j] : offsets[j + 1]]
        edges = charts["q_del"]["second_edges"]
        windows.append(
            dict(
                state_id=state["state_id"],
                center=state["bias"]["centers_A"],
                force_constants=state["bias"]["force_constants"],
                median_actual_q_A=np.median(values, axis=0).tolist(),
                min_actual_q_A=values.min(axis=0).tolist(),
                max_actual_q_A=values.max(axis=0).tolist(),
                qdel_edges=edges.tolist(),
                qdel_hist_mass=(
                    np.histogram(values[:, 2], edges)[0] / len(values)
                ).tolist(),
            )
        )
    overlap = json.loads((checkpoint / "point.json").read_text())["overlap"]
    pairs = []
    for (i, left), (j, right) in itertools.combinations(enumerate(windows, 122), 2):
        if left["center"][0] != right["center"][0]:
            continue
        x, y = q[offsets[i] : offsets[i + 1], 2], q[offsets[j] : offsets[j + 1], 2]
        pairs.append(
            dict(
                left=left["state_id"],
                right=right["state_id"],
                qdel_histogram_intersection_0p05A=histogram_intersection(x, y, 0.05),
                MBAR_forward=overlap[i][j],
                MBAR_reverse=overlap[j][i],
            )
        )
    sensitivity = [
        dict(
            contact_A=bond,
            proton_A=proton,
            populations={
                k: float(w[mask].sum())
                for k, mask in chemical_masks(a, bond, proton).items()
            },
        )
        for bond, proton in itertools.product((1.7, 1.8, 1.9), (1.2, 1.3, 1.4))
    ]
    write(
        output / "physical_populations.json",
        dict(
            common_ES_mass=es,
            populations={k: float(w[mask].sum()) for k, mask in masks.items()},
            native_owner_populations={
                key: {
                    str(int(owner)): float(w[a[key] == owner].sum())
                    for owner in np.unique(a[key])
                }
                for key in ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")
            },
            sensitivity=sensitivity,
            chart_support={
                k: dict(
                    outside_frames=0,
                    occupied_cells=int((v["mass"] > 0).sum()),
                    low_ESS_cells=int(v["low_ess"].sum()),
                    low_ESS_mass=float(v["mass"][v["low_ess"]].sum()),
                )
                for k, v in charts.items()
            },
            windows=windows,
            pairs=pairs,
            baseline_scope="Frozen122histories plus all24 registered new pilots",
            caveat="Conditional populations, not a converged PMF or physical barrier; legacy hard/BGP diagnostic only",
        ),
    )
    figures(charts, windows, output)
    write(
        output / "acceptance.json",
        dict(
            process_complete=True,
            frames=len(q),
            states=len(counts),
            full_fixed_grid_coverage=True,
            primary_replacement=False,
            sampling_converged=False,
            checkpoint_acceptance_sha256=digest(checkpoint / "acceptance.json"),
        ),
    )


def main(config_path: Path) -> None:
    """Wait for atomic accepted checkpoints and stop explicitly on failure or72h."""
    config = json.loads(config_path.read_text())
    config_hash = digest(config_path)
    started, done = time.monotonic(), set()
    try:
        journal("intent", "Start independent physical-grid postfit reporter")
        while time.monotonic() - started < 72 * 3600:
            if digest(config_path) != config_hash:
                raise ValueError("Immutable postfit configuration changed")
            for path, expected in config["pinned_sha256"].items():
                if digest(Path(path)) != expected:
                    raise ValueError("Pinned postfit source/input changed")
            for horizon in (10, 15):
                checkpoint = Path(config["sidecar"]) / f"production_{horizon}ps"
                if horizon not in done and (checkpoint / "acceptance.json").exists():
                    journal("intent", f"Report physical maps/populations at{horizon}ps")
                    report(checkpoint, config, WORK / f"production_{horizon}ps")
                    done.add(horizon)
                    journal(
                        "outcome", f"Completed physical maps/populations at{horizon}ps"
                    )
            write(
                WORK / "status.json",
                dict(
                    status="completed" if len(done) == 2 else "waiting",
                    completed_ps=sorted(done),
                ),
            )
            if len(done) == 2:
                return
            status = Path(config["sidecar"]) / "monitor_status.json"
            if status.exists() and json.loads(status.read_text())["status"] == "failed":
                raise ValueError(
                    "Upstream native/MBAR sidecar failed; no infinite wait"
                )
            time.sleep(300)
        raise TimeoutError("Postfit reporting72hour deadline reached")
    except Exception as error:
        journal(
            "outcome", f"Physical reporter stopped: {type(error).__name__}: {error}"
        )
        write(
            WORK / "status.json",
            dict(
                status="failed",
                error=f"{type(error).__name__}: {error}",
                completed_ps=sorted(done),
            ),
        )
        raise


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main(Path(sys.argv[1]))
