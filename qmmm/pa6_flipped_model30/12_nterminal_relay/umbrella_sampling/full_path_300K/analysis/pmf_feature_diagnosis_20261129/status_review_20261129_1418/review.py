"""Freeze accepted equilibration observations; report diagnostic overlap only."""

from __future__ import annotations

from collections import Counter
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    """Write hash-pinned tables and equilibration-only coordinate figures."""
    out = Path(__file__).resolve().parent
    base = out.parent
    sources: dict[str, str] = {}

    def read(path: Path) -> str:
        data = path.read_bytes()
        sources[str(path)] = hashlib.sha256(data).hexdigest()
        return data.decode()

    registry = json.loads(read(base / "corrective/24_worker_registry_azalea.json"))
    geometry_text = read(base / "sampling/sidecar/run_20261129/geometry_latest.json")
    (out / "geometry_snapshot.json").write_text(geometry_text)
    geometry = json.loads(geometry_text)
    read(out / "native_progress_retry.json")
    variables = [
        "q_acyl_A",
        "q_del_A",
        "q_act_A",
        "r_og1_hg1",
        "r_nalpha_hg1",
        "r_nleave_hg1",
        "r_c_og1",
        "r_c_n",
        "r_nalpha_h1",
        "r_nalpha_h2",
    ]
    rows = []
    samples = {}
    durations = []
    for worker in registry["workers"]:
        label = worker["label"]
        state_id = Path(worker["prepared"]).parent.name + "/" + label
        blocks = sorted(
            (
                b
                for b in geometry["geometry"]
                if b["state_id"] == state_id and "equilibration" in b["stage"]
            ),
            key=lambda b: b["stage"],
        )
        frames = []
        for index, block in enumerate(blocks):
            paths = block["source_sha256"]
            raw = Path(next(p for p in paths if p.endswith("raw_features.csv")))
            text = read(raw)
            if sources[str(raw)] != paths[str(raw)]:
                raise ValueError(f"Changed accepted input {raw}")
            chunk = list(csv.DictReader(text.splitlines()))
            if len(chunk) != block["frames"]:
                raise ValueError(f"Frame count mismatch {raw}")
            for frame in chunk:
                frame["r_nalpha_hg1"] = float(frame["q_del_A"]) + float(
                    frame["r_nleave_hg1"]
                )
                frame["equil_time_ps"] = index + float(frame["time_ps"])
            frames.extend(chunk)
            process = Path(next(p for p in paths if p.endswith("process.json")))
            info = json.loads(read(process))
            durations.append(
                (
                    datetime.fromisoformat(info["ended_utc"])
                    - datetime.fromisoformat(info["started_utc"])
                ).total_seconds()
                / 3600
            )
        values = {v: np.asarray([float(f[v]) for f in frames]) for v in variables}
        samples[label] = (values, frames)
        bias = next(s["bias"] for s in worker["stages"] if s["kind"] == "production")
        row = dict(
            label=label,
            group=worker["group"],
            accepted_equil_ps=len(blocks),
            frames=len(frames),
            center_A=bias["centers_A"],
            k=bias["force_constants"],
        )
        row["all_equil"] = {
            v: dict(mean=float(a.mean()), min=float(a.min()), max=float(a.max()))
            for v, a in values.items()
        }
        row["last_1ps"] = {
            v: dict(
                mean=float(a[-20:].mean()),
                min=float(a[-20:].min()),
                max=float(a[-20:].max()),
            )
            for v, a in values.items()
        }
        row["owners"] = {
            v: dict(Counter(f[v] for f in frames))
            for v in ["hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner"]
        }
        row["last_1ps_target_in_observed_range"] = bool(
            values["q_del_A"][-20:].min()
            <= bias["centers_A"][1]
            <= values["q_del_A"][-20:].max()
        )
        rows.append(row)
    pairs = []
    for worker in registry["workers"]:
        label = worker["label"]
        if "original" in label:
            partner = label.replace("original", "late")
        elif label.endswith("before"):
            partner = label.replace("before", "after")
        else:
            continue
        metrics = {}
        for variable in variables:
            a = samples[label][0][variable][-20:]
            b = samples[partner][0][variable][-20:]
            width = 0.05
            edges = np.arange(
                np.floor(min(a.min(), b.min()) / width) * width,
                np.ceil(max(a.max(), b.max()) / width) * width + 1.01 * width,
                width,
            )
            pa = np.histogram(a, bins=edges)[0] / len(a)
            pb = np.histogram(b, bins=edges)[0] / len(b)
            metrics[variable] = dict(
                histogram_intersection=float(np.minimum(pa, pb).sum()),
                signed_mean_difference_A=float(a.mean() - b.mean()),
            )
        pairs.append(dict(first=label, second=partner, last_1ps=metrics))
    result = dict(
        snapshot_utc=geometry["utc"],
        native_utc=json.loads((out / "native_progress_retry.json").read_text())["utc"],
        workers=rows,
        pairs=pairs,
        accepted_production_ps=geometry["worker_production_ps"],
        failed=geometry["failed"],
        stage_hours=dict(
            min=min(durations), median=float(np.median(durations)), max=max(durations)
        ),
        histogram_bin_width_A=0.05,
        histogram_scope="last accepted 1ps equilibration, 20 frames",
        notes=[
            "Equilibration diagnostics only; all production blocks unaccepted at snapshot.",
            "q_del and q_acyl are restrained; agreement does not establish mixing.",
            "Nalpha-HG1 reconstructed exactly from q_del + Nleave-HG1; heavy N-N unavailable.",
            "No independent samples/ESS or MBAR overlap claim; no new discard cutoff.",
        ],
        source_sha256=sources,
    )
    (out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    fig, axes = plt.subplots(3, 1, figsize=(11, 10), constrained_layout=True)
    for label, (values, frames) in samples.items():
        if "bridge" not in label:
            continue
        target = next(r["center_A"][1] for r in rows if r["label"] == label)
        color = plt.cm.viridis((target + 2.65) / 1.75)
        style = "-" if "original" in label else "--"
        for ax, var in zip(axes, ["q_del_A", "q_act_A", "r_og1_hg1"], strict=True):
            ax.plot(
                [f["equil_time_ps"] for f in frames],
                values[var],
                style,
                color=color,
                alpha=0.7,
                linewidth=0.8,
            )
            ax.set_ylabel(var + " (Å)")
    axes[0].set_title(
        "Accepted equilibration only: bridge original solid / late dashed; color = target"
    )
    axes[-1].set_xlabel("Equilibration time (ps); approach ramps excluded")
    fig.savefig(out / "bridge_equilibration_timeseries.png", dpi=170)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), constrained_layout=True)
    for ax, variable in zip(axes, ["q_del_A", "q_act_A"], strict=True):
        matrix = np.array(
            [[p["last_1ps"][variable]["histogram_intersection"]] for p in pairs]
        )
        im = ax.imshow(matrix, vmin=0, vmax=1, cmap="viridis", aspect="auto")
        ax.set_yticks(range(len(pairs)), [p["first"] for p in pairs], fontsize=8)
        ax.set_xticks([0], [variable])
        for i, value in enumerate(matrix[:, 0]):
            ax.text(0, i, f"{value:.2f}", ha="center", va="center", color="white")
    fig.colorbar(im, ax=axes, label="Histogram intersection, 0.05 Å bins")
    fig.suptitle(
        "Opposite-start diagnostic overlap: last accepted 1ps EQUIL only (20 frames)"
    )
    fig.savefig(out / "equilibration_pair_overlap.png", dpi=170)
    plt.close(fig)
    lines = [
        "# Targeted 24-worker early diagnostic",
        "",
        f"Snapshot: {geometry['utc']}",
        "",
        "All 24 native engines live; accepted production: 0 ps. Five equilibration ps accepted per worker.",
        "Restrained-coordinate agreement is target capture, not proof of independent mixing.",
        "",
        "| History | qdel target | Last-ps qdel mean/range | Last-ps qact mean | HG1 owners |",
        "|---|---:|---|---:|---|",
    ]
    for r in rows:
        d = r["last_1ps"]["q_del_A"]
        lines.append(
            f"| {r['label']} | {r['center_A'][1]:.2f} | {d['mean']:.3f} [{d['min']:.3f},{d['max']:.3f}] | {r['last_1ps']['q_act_A']['mean']:.3f} | {r['owners']['hg1_owner']} |"
        )
    lines.extend(
        [
            "",
            "Full unrestrained contact distributions, owner counts, opposite-start comparisons and source hashes: summary.json.",
            "No PMF regeneration is eligible; fixed first 5ps production discard is unchanged.",
        ]
    )
    (out / "README.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
