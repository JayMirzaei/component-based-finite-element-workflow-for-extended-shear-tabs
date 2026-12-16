"""Queue lines for the building-type loading path (parametric study, path b).

The beam is simply supported: the shear tab at one end, a roller at the other end (x_T = L, uT = 0,
T_roller = 1). One point load is pushed down at a = (1 - 1/sqrt(2)) L = 0.293 L from the connection: for an
elastic beam this gives the same end rotation per unit end shear as a uniformly distributed load,
theta / V = a (2L - a) / (6 EI) = L^2 / (12 EI). The girder top flange is held by the floor slab
(slab_top = 2: no horizontal movement and no tilt of the top face); the bottom flange is free.

    .venv/bin/python src/building_path.py [--spans 15,25] data/connections/p_*.json >> models/queue.txt   (then src/run_queue.sh)
Default spans: 15 d and 25 d (short and long floor beams); 20 d was also run.
"""
import json
import math
import os
import sys

SPAN_TO_DEPTH = 20.0      # typical floor beam
U_LOAD = -150.0           # imposed displacement at the load point for L = 20 d (mm), scaled by (L / 20 d)^2:
                          # about 3 times the elastic deflection at the beam plastic moment


def line(conn_path, span_to_depth=SPAN_TO_DEPTH, extra=""):
    c = json.load(open(conn_path))
    suffix = f"_b{span_to_depth:.0f}"
    L = round(span_to_depth * c["beam"]["d"], -2)
    a = round((1.0 - 1.0 / math.sqrt(2.0)) * L, 0)
    name = os.path.splitext(os.path.basename(conn_path))[0] + suffix
    args = (f"--conn {conn_path} --set x_T={L:.1f} --set x_C={a:.1f} --set uT=0.0 --set T_roller=1 "
            f"--set uC={U_LOAD * (span_to_depth / 20.0) ** 2:.1f} --set slab_top=2 --set weld_spring=1{extra}")
    return f"{name} | gen_springbolt | {args}"


if __name__ == "__main__":
    args, spans = sys.argv[1:], [15.0, 25.0]
    if args and args[0] == "--spans":
        spans, args = [float(v) for v in args[1].split(",")], args[2:]
    for p in args:
        for sd in spans:
            print(line(p, sd))
