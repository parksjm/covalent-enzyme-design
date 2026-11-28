"""Stream exact hash-checked native NetCDF atom columns without remote writes."""

from __future__ import annotations

import io
import json
import logging
import shlex
import subprocess
from pathlib import Path

import numpy as np

REMOTE_CODE = """
import hashlib,io,json,sys
import numpy as np
from scipy.io import netcdf_file
request=json.load(sys.stdin)
xyz=[];boxes=[];times=[];identities={}
for part in request['parts']:
    path=part['source']
    digest=hashlib.sha256()
    with open(path,'rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):digest.update(block)
    if digest.hexdigest()!=part['sha256']:raise ValueError('Source hash mismatch '+path)
    identities[path]=digest.hexdigest()
    with netcdf_file(path,'r',mmap=True) as nc:
        for frame in part['frames1based']:
            values=nc.variables['coordinates'][frame-1].copy()
            if request['atom_indices0based'] is not None:
                values=values[request['atom_indices0based']]
            xyz.append(values)
            boxes.append(np.r_[nc.variables['cell_lengths'][frame-1].copy(),
                               nc.variables['cell_angles'][frame-1].copy()])
            times.append(float(nc.variables['time'][frame-1]))
out=io.BytesIO()
np.savez_compressed(out,coordinates=np.asarray(xyz),boxes=np.asarray(boxes),
                   time_ps=np.asarray(times),source_hashes_json=json.dumps(identities))
sys.stdout.buffer.write(out.getvalue())
"""


def extract(request: dict, output: Path) -> None:
    """Read authorized Azalea sources and save returned physical coordinates.

    Args:
        request: Ordered source paths, SHA256 values, source frames and atom IDs.
        output: New local NPZ path; refuses to overwrite earlier evidence.
    """
    if output.exists():
        raise FileExistsError(output)
    command = [
        "ssh",
        "-i",
        "/home/jpc/.ssh/id_ed25519_aster",
        "-o",
        "BatchMode=yes",
        "azalea",
        shlex.join(["/data/jpc/code/ambertools26/venv/bin/python", "-c", REMOTE_CODE]),
    ]
    result = subprocess.run(
        command, input=json.dumps(request).encode(), capture_output=True, check=True
    )
    # Validate the complete streamed container before publishing the local artifact.
    with np.load(io.BytesIO(result.stdout)) as data:
        if not np.isfinite(data["coordinates"]).all():
            raise ValueError("Nonfinite native coordinates")
    output.write_bytes(result.stdout)
    logging.info("Saved exact native coordinate subset to %s", output)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(json.loads(args.request.read_text()), args.output)
