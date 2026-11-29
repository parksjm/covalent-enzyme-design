"""Verify confined4 exact Azalea release without launching MD."""

import json, logging, os, socket, sys
from pathlib import Path

B = Path(__file__).resolve().parent
sys.path.insert(0, str(B / "source_snapshot_v2"))
from nyl12_covalent.relay_targeted import verify_target
from nyl12_covalent.neb_umbrella_campaign import digest

if socket.gethostname().split(".")[0] != "azalea":
    raise ValueError("Azalea required")
r = json.loads((B / "confined4_launch_ready.json").read_text())
if digest(Path(r["launch_script"])) != r["launch_script_sha256"]:
    raise ValueError("Launch script changed")
c = verify_target(Path(r["prepared"]), r["prepared_sha256"])
if len(c["windows"]) != 4:
    raise ValueError("Require4histories")
if any(
    w["bias"]["feature_names"] != ["q_acyl", "q_del"]
    or w["bias"]["force_constants"] != [25.0, 100.0]
    for w in c["windows"]
):
    raise ValueError("Unexpected bias")
if os.getloadavg()[0] + 4 > os.cpu_count():
    raise RuntimeError("Insufficient recent CPU capacity")
logging.basicConfig(level=logging.INFO)
logging.info(
    "Confined4 fullhashes PASS; CPUs=%s load=%s", os.cpu_count(), os.getloadavg()
)
(B / "confined4_remote_prelaunch_pass.json").write_text(
    json.dumps(
        dict(
            passed=True,
            cpus=os.cpu_count(),
            load=os.getloadavg(),
            prepared_sha256=r["prepared_sha256"],
            md_launched=False,
        ),
        indent=2,
    )
    + "\n"
)
