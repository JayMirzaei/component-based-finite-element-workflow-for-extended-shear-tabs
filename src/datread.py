"""Reader for CalculiX .dat print output (*NODE PRINT and *SECTION PRINT blocks).

read_dat(path) -> list of records dict(kind, set, time, step, values)
  kind 'U' / 'RF' (per node: {node: (x,y,z)}), 'RFTOT' (total force),
  'SOF' (surface force and moment: dict(F=(fx,fy,fz), M0=..., cg=..., normal=..., Mcg=...)).
Steps are counted from the restart of the time value (CalculiX resets step time each step).
"""
import re

import numpy as np

HDR = re.compile(r"^\s*(displacements|forces|total force|statistics for surface set)\b(?:.*?for set)?\s+(\S+)\s+and time\s+(\S+)")


def _floats(line):
    return [float(t) for t in line.split()]


def read_dat(path):
    recs = []
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        m = HDR.match(lines[i])
        if not m:
            i += 1
            continue
        kind, sname, t = m.group(1), m.group(2), float(m.group(3))
        i += 1
        if kind == "statistics for surface set":
            vals = []
            while len(vals) < 4 and i < len(lines):
                s = lines[i].strip()
                if s and re.match(r"^[-\d.]", s):
                    vals.append(_floats(s))
                i += 1
            recs.append(dict(kind="SOF", set=sname, time=t,
                             values=dict(F=vals[0][:3], M0=vals[0][3:6], cg=vals[1][:3],
                                         normal=vals[1][3:6], Mcg=vals[2][:3])))
            continue
        rows = {}
        while i < len(lines) and not lines[i].strip():
            i += 1
        while i < len(lines) and lines[i].strip() and re.match(r"^\s*-?\d", lines[i]):
            v = _floats(lines[i])
            if kind == "total force":
                rows = v[:3]
            else:
                rows[int(v[0])] = v[1:4]
            i += 1
        recs.append(dict(kind={"displacements": "U", "forces": "RF", "total force": "RFTOT"}[kind],
                         set=sname, time=t, values=rows))
    # number steps: a step starts whenever the time of a given (kind, set) series drops or repeats
    last = {}
    step_of = {}
    for r in recs:
        k = (r["kind"], r["set"])
        if k in last and r["time"] <= last[k][0]:
            last[k] = (r["time"], last[k][1] + 1)
        elif k not in last:
            last[k] = (r["time"], 1)
        else:
            last[k] = (r["time"], last[k][1])
        r["step"] = last[k][1]
    return recs


def series(recs, kind, sname, fn):
    """[(step, time, fn(values))] for one output series."""
    return [(r["step"], r["time"], fn(r["values"])) for r in recs if r["kind"] == kind and r["set"] == sname.upper()]
