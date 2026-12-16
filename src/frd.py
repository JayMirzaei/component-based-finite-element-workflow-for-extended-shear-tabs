"""Minimal reader for CalculiX ASCII .frd result files (nodal blocks only).

Reads <name>.frd, or <name>.frd.gz when only the compressed file is present (finished runs are gzipped to save disk).
"""
import gzip
import os

import numpy as np


def read_frd(path):
    """Return (coords, blocks).
    coords: dict node_id -> (x, y, z)
    blocks: list of dict(time, step, name, ids (np.int64 array), vals (N x ncomp array))
    """
    coords_ids, coords_xyz = [], []
    blocks = []
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path = path + ".gz"
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        line = f.readline()
        while line:
            key = line[:6].strip()
            if key == "2C":                      # nodal coordinates
                line = f.readline()
                while line and line[:3] == " -1":
                    coords_ids.append(int(line[3:13]))
                    coords_xyz.append((float(line[13:25]), float(line[25:37]), float(line[37:49])))
                    line = f.readline()
                continue
            if key == "3C":                      # elements: skip
                line = f.readline()
                while line and line[:3] != " -3":
                    line = f.readline()
                line = f.readline()
                continue
            if line[:6] == "  100C":             # nodal results block
                # header: '  100CL' + stuff ; time at cols 12:24, step no at 59:64 (approx) -> use split
                toks = line.split()
                time = float(toks[2]) if len(toks) > 2 else float(line[12:24])
                step = int(toks[1]) - 100
                line = f.readline()              # ' -4  NAME  ncomp ...'
                name = line[5:13].strip()
                ncomp = int(line[13:18])
                line = f.readline()
                while line and line[:3] == " -5":
                    line = f.readline()
                ids, vals = [], []
                while line and line[:3] == " -1":
                    ids.append(int(line[3:13]))
                    body = line.rstrip("\n")[13:]
                    row = [float(body[12 * j:12 * j + 12]) for j in range(len(body) // 12)]
                    if ncomp > 6 and len(row) == 6:
                        line = f.readline()      # ' -2' continuation
                        body = line.rstrip("\n")[13:]
                        row += [float(body[12 * j:12 * j + 12]) for j in range(len(body) // 12)]
                    vals.append(row)
                    line = f.readline()
                blocks.append(dict(time=time, step=step, name=name,
                                   ids=np.array(ids, dtype=np.int64), vals=np.array(vals)))
                continue
            line = f.readline()
    coords = dict(zip(coords_ids, coords_xyz))
    return coords, blocks
