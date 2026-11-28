"""Retained deterministic recovery completion and comparison command."""
from pathlib import Path
import hashlib
import importlib.util
import json
import time

ROOT = Path(__file__).resolve().parent
PLAN = json.loads((ROOT / "worker0_plan.json").read_text())
while any(json.loads((ROOT / f"jobs/worker{i}/status.json").read_text())["exit_status"] is None for i in (0, 1)):
    time.sleep(60)
summary = {"target_phi_sign": 1, "cases": {}, "input_sha256": {}}
for case in PLAN["cases"]:
    path = ROOT / "relaxation" / ("failure_census_" + case["case"] + ".json")
    data = path.read_bytes()
    summary["input_sha256"][str(path)] = hashlib.sha256(data).hexdigest()
    summary["cases"].update(json.loads(data)["cases"])
(ROOT / "controller").mkdir(exist_ok=False)
(ROOT / "controller/summary.json").write_text(json.dumps(summary, indent=2) + "\n")
spec = importlib.util.spec_from_file_location("recovery_geometry", ROOT / "source_snapshot/scripts/summarize_original_matched_geometry.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
module.summarize_cohort(ROOT, ROOT / "comparison")
rows, sites, native = [], [], {}
for name, result in summary["cases"].items():
    path = ROOT / "relaxation" / name / "native_all48_positive_gate.json"
    gate = json.loads(path.read_text())
    rows.extend({**row, "case": name, "snapshot": "native"} for row in gate["all_amide_site_rows"])
    selected = module._site_rows(name, "native", gate)
    sites.extend(selected)
    native[name] = {"status": result["status"], "amber_launched": result.get("amber_launched", False), "force_converged": result.get("force_converged"), "native_positive_ab": gate["assigned_ab_count"], "native_site_assignments": selected, "assembly": json.loads((path.parent / "assembly_precheck.json").read_text()), "native_gate_sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
module._table(ROOT / "comparison/native_all_amide_geometry.csv", rows)
module._table(ROOT / "comparison/native_active_site_comparison.csv", sites)
(ROOT / "comparison/native_summary.json").write_text(json.dumps({"target_phi_sign": 1, "cases": native, "native_geometry_rows": len(rows), "native_site_rows": len(sites), "original_ipsae2_reused": str(ROOT.parent / "postprocessing/ipsae2")}, indent=2) + "\n")
