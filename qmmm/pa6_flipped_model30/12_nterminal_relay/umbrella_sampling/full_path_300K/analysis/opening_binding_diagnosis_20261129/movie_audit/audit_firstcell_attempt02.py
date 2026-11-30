"""Extract only nine named atoms per physical firstcell frame, then measure."""

from __future__ import annotations
import collections
from collections.abc import Callable
import csv
import hashlib
import json
import logging
import subprocess
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from nyl12_covalent.active_site_geometry import angle_degrees, projected_herschlag_phi

WORK = Path(__file__).resolve().parent
IDS = [13916, 19917, 19916, 19929, 19915, 1638, 2732, 13917, 13905]


def main() -> None:
    """Read named native frames, preserve coordinate extracts and weighted metrics."""
    source = WORK.parent / "pmf_audit/first_bgp_bin_native_map.csv"
    rows = list(csv.DictReader(source.open()))
    grouped = collections.defaultdict(list)
    for row in rows:
        grouped[row["local_trajectory"]].append(row)
    coords, absent, evidence = {}, {}, []
    for path, group in grouped.items():
        if not Path(path).exists():
            absent[path] = [
                [int(r["pool_row"]), int(r["native_frame_1based"]) - 1] for r in group
            ]
            continue
        with netcdf_file(path, "r", mmap=True) as nc:
            for row in group:
                coords[row["pool_row"]] = (
                    np.asarray(
                        nc.variables["coordinates"][
                            int(row["native_frame_1based"]) - 1, np.array(IDS) - 1, :
                        ],
                        float,
                    )
                    .copy()
                    .tolist()
                )
        evidence.append(dict(path=path, frames=len(group), mode="local-read-only"))
    (WORK / "firstcell_remote_request_attempt02.json").write_text(
        json.dumps(absent) + "\n"
    )
    if absent:
        code = "import json,numpy as np\nfrom scipy.io import netcdf_file\n"
        code += (
            "request=" + repr(absent) + "\nids=np.array(" + repr(IDS) + ")-1\nout={}\n"
        )
        code += "for path,frames in request.items():\n with netcdf_file(path,'r',mmap=True) as nc:\n  for row,index in frames:\n   out[str(row)]=np.asarray(nc.variables['coordinates'][index,ids,:],float).copy().tolist()\n"
        code += "json.dump(out,__import__('sys').stdout)\n"
        (WORK / "read_selected_azalea_attempt02.py").write_text(code)
        command = [
            "ssh",
            "-o",
            "BatchMode=yes",
            "-o",
            "ConnectTimeout=15",
            "azalea",
            "env",
            "LD_LIBRARY_PATH=/data/jpc/code/ambertools26/venv/lib",
            "OMP_NUM_THREADS=1",
            "OPENBLAS_NUM_THREADS=1",
            "/data/jpc/code/ambertools26/venv/bin/python",
            "-",
        ]
        result = subprocess.run(
            command, input=code, text=True, capture_output=True, timeout=90, check=False
        )
        (WORK / "azalea_extract_stderr_attempt02.txt").write_text(result.stderr)
        (WORK / "azalea_extract_process_attempt02.json").write_text(
            json.dumps(dict(command=command, returncode=result.returncode), indent=2)
        )
        if result.returncode == 0:
            remote = json.loads(result.stdout)
            (WORK / "azalea_selected_coordinates_attempt02.json").write_text(
                result.stdout + "\n"
            )
            coords.update(remote)
            evidence.extend(
                dict(path=path, frames=len(group), mode="azalea-read-only")
                for path, group in absent.items()
            )
        else:
            logging.error("Azalea read-only extract failed: %s", result.stderr[-2000:])
    (WORK / "firstcell_selected_coordinates_attempt02.json").write_text(
        json.dumps(coords) + "\n"
    )
    metrics = []
    for row in rows:
        key = row["pool_row"]
        if key not in coords:
            continue
        og, oxygen, carbon, nitrogen, adjacent, phe, asn, hg, thrn = np.asarray(
            coords[key]
        )
        r = dict(
            pool_row=int(key),
            state_id=row["state_id"],
            firstbin_weight_fraction=float(row["firstbin_weight_fraction"]),
            bgp=float(row["bgp"]),
            hard=float(row["hard"]),
            source=row["local_trajectory"],
            native_frame_1based=int(row["native_frame_1based"]),
        )
        r.update(
            og1_c_A=float(np.linalg.norm(og - carbon)),
            oxygen_phe_n_A=float(np.linalg.norm(oxygen - phe)),
            oxygen_asn_nd2_A=float(np.linalg.norm(oxygen - asn)),
            bd_deg=angle_degrees(og, carbon, oxygen),
            phi_deg=projected_herschlag_phi(og, oxygen, carbon, nitrogen, adjacent),
            hg1_og1_A=float(np.linalg.norm(hg - og)),
            hg1_thr_n_A=float(np.linalg.norm(hg - thrn)),
        )
        metrics.append(r)
    with (WORK / "firstcell_native_metrics_attempt02.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metrics[0]))
        writer.writeheader()
        writer.writerows(metrics)
    covered = sum(r["firstbin_weight_fraction"] for r in metrics)

    def weight(test: Callable[[dict], bool]) -> float:
        return sum(r["firstbin_weight_fraction"] for r in metrics if test(r))

    summary = dict(
        total_firstcell_rows=len(rows),
        measured_rows=len(metrics),
        covered_firstcell_mass=covered,
        negative_phi_firstcell_mass=weight(lambda r: r["phi_deg"] < 0),
        both_oxy_over4A_firstcell_mass=weight(
            lambda r: r["oxygen_phe_n_A"] > 4 and r["oxygen_asn_nd2_A"] > 4
        ),
        oxy_both_under3p5A_firstcell_mass=weight(
            lambda r: r["oxygen_phe_n_A"] < 3.5 and r["oxygen_asn_nd2_A"] < 3.5
        ),
        positive_phi_bd85to125_oxyunder3p5_firstcell_mass=weight(
            lambda r: (
                r["phi_deg"] > 0
                and 85 <= r["bd_deg"] <= 125
                and r["oxygen_phe_n_A"] < 3.5
                and r["oxygen_asn_nd2_A"] < 3.5
            )
        ),
        caveat="Mass uses original complete firstcell denominator; no normalization over only covered rows; geometric thresholds diagnostic, not newly adopted acceptance rules.",
        source_map_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        atom_ids1based=IDS,
        sources=evidence,
    )
    (WORK / "firstcell_native_summary_attempt02.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    logging.info(
        "Firstcell geometry %s", {k: v for k, v in summary.items() if k != "sources"}
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
