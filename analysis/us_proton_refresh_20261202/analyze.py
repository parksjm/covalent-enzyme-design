"""Refresh accepted DIRECT opposite-start and midpoint-pilot support."""

import ast
import base64
from collections import Counter
import hashlib
import importlib.util
import io
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qualified", BASE.parent / "mechanism_support_review_20261202/analyze_direct.py")
qualified = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qualified)


def counts(values: list) -> dict:
    """Return JSON-safe frequency counts."""
    return dict(Counter(values))


def main() -> None:
    """Analyze all uncensored post-discard native observations."""
    native = json.loads((BASE / "direct_native.json").read_text())
    result = {"observed_utc": native["observed_utc"], "excluded_equilibration_ps": 5, "production_discard_once_ps": 5, "coordinate_order": ["q_acyl", "q_act", "q_del"], "accepted_for_pooling": False, "sampling_converged": False, "histories": {}, "joint_intersections": []}
    samples = {}
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    for index, (name, history) in enumerate(native["histories"].items()):
        matrices = []
        rows = []
        for stage in history["stages"]:
            raw = base64.b64decode(stage["cache_base64"])
            cache_path = stage["path"] + "/samples_and_cross_bias.npz"
            assert hashlib.sha256(raw).hexdigest() == stage["hashes"][cache_path]
            with np.load(io.BytesIO(raw)) as data:
                q = data["q3"] if "q3" in data else data["feature_values"]
                assert q.shape == (100, 3)
                matrices.append(q.copy())
            assert len(stage["inventory"]["hydrogen_pool_1based"]) == 9
            rows.extend(stage["rows"])
        q = np.concatenate(matrices)
        samples[name] = q
        hydrogens = {}
        for hydrogen in history["stages"][0]["inventory"]["hydrogen_pool_1based"]:
            labels = []
            nearest = []
            for row in rows:
                frame = ast.literal_eval(row["hydrogen_owner_distances_A"])
                ranked = sorted((float(v), str(k)) for k, v in frame[hydrogen].items())
                first, second = ranked[:2]
                shared = second[0] - first[0] < .2 or (first[0] >= 1.1 and second[0] <= 1.3)
                labels.append("shared" if shared else first[1])
                nearest.append(first[1])
            deep = [label for label in labels if label != "shared"]
            hydrogens[str(hydrogen)] = {"deep_or_shared_counts": counts(labels), "nearest_owner_counts": counts(nearest), "deep_owner_changes_through_shared": counts([f"{a}->{b}" for a,b in zip(deep,deep[1:]) if a != b]), "early_half": counts(labels[:100]), "late_half": counts(labels[100:])}
        row = {"native_state": history["state"], "frames": len(q), "retained_ps": 10, "q3_quantiles_05_50_95_A": np.quantile(q,[.05,.5,.95],axis=0).tolist(), "early_half_q3_mean_A": q[:100].mean(0).tolist(), "late_half_q3_mean_A": q[100:].mean(0).tolist(), "half_mean_drift_A": (q[100:].mean(0)-q[:100].mean(0)).tolist(), "hydrogens": hydrogens, "real_NO_bound_QM_hydrogens": 9, "coordination_mean": {key: float(np.mean([float(r[key]) for r in rows])) for key in ["cn_nleave_hpool","cn_og1_hpool","cn_nalpha_hpool"]}, "tracked_h1_h2_owner_counts": {key: counts([r[key] for r in rows]) for key in ["nalpha_h1_owner","nalpha_h2_owner"]}}
        if name.startswith("qact"):
            target = -.3 if "minus" in name else .3
            row["q_act_target_A"] = target
            row["fraction_within_0p3A_target"] = float(np.mean(np.abs(q[:,1]-target)<=.3))
            row["additional_bias_mean_kcal_mol"] = float(np.mean(10*(q[:,1]-target)**2))
        result["histories"][name] = row
        panel = 0 if name.startswith("pair26") else 1 if name.startswith("pair27") else 2 if "minus" in name else 3
        axes.flat[panel].scatter(q[:,1],q[:,2],s=6,alpha=.45,label=name)
    for group in [("pair26_Nalpha","pair26_Nleave","pair26_OG"),("pair27_Nalpha","pair27_Nleave","pair27_OG"),("qact_minus03_Nalpha","qact_minus03_OG"),("qact_plus03_Nalpha","qact_plus03_OG")]:
        for i,left in enumerate(group):
            for right in group[i+1:]:
                result["joint_intersections"].append({"left":left,"right":right,"full3D_fixed0p2A_intersection":qualified.intersection(samples[left],samples[right])})
    for ax,title in zip(axes.flat,["Original window026","Original window027","Pilot target −0.3 Å; coefficient10","Pilot target +0.3 Å; coefficient10"]):
        ax.set(xlabel="q_act (Å)",ylabel="q_del (Å)",title=title)
        ax.legend(fontsize=7)
        ax.grid(alpha=.2)
    fig.suptitle("Accepted post-discard10ps per history; all frames retained; diagnostic only")
    fig.tight_layout()
    fig.savefig(BASE/"direct_opposite_start_joint.png",dpi=170)
    plt.close(fig)
    (BASE/"direct_support.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    lines=[f"# Proton support refresh\n\nObserved {native['observed_utc']}. All10histories completed15ps production; 10ps/200frames per history retained after once-only5ps production discard and separate5ps equilibration exclusion. Diagnostic histories remain excluded from PMFs.\n", "|History|HG1 shared/deep counts|q_act median Å|q_del median Å|half q_act drift Å|", "|---|---|---:|---:|---:|"]
    for n,r in result["histories"].items():
        lines.append(f"|{n}|{r['hydrogens']['13917']['deep_or_shared_counts']}|{r['q3_quantiles_05_50_95_A'][1][1]:.3f}|{r['q3_quantiles_05_50_95_A'][1][2]:.3f}|{r['half_mean_drift_A'][1]:+.3f}|")
    lines.append("\nAll9realN/O-boundQM hydrogens evaluated with shared states explicit. Fixed0.2Å full3D histogram intersections and both descriptive halves are in direct_support.json. Native cache byte hashes were verified. No statistical fit, source-pinned release, sampling job or Hamiltonian changed.")
    (BASE/"report.md").write_text("\n".join(lines)+"\n")


if __name__ == "__main__":
    main()
