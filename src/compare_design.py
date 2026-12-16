"""Parametric study table: FE resistance vs the factored resistance checked to CSA S16 / AISC 360.

For each finished parametric run models/p_<connection>_<path>/ the table gives
  R_f      factored shear resistance of the connection, checked to CSA S16 and AISC 360 (shear only), stored in
           data/connections/p_<connection>.json under "design" (governing check in "governing_check");
  R_FE     FE resistance from post_sheartab.py: bolt fracture deformation or weld group fracture, else the
           largest shear reached (beam plastic hinge on the building path);
  web 5mm  shear at which the girder web under the tab has deflected 5 mm out of plane (separate deformation
           measure, not a limit in R_FE);
and their ratios to R_f.

    .venv/bin/python src/compare_design.py [--csv results/table_design_vs_fe.csv]
"""
import argparse
import csv
import glob
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PATHS = {"b15": "building, L = 15 d", "b20": "building, L = 20 d", "b25": "building, L = 25 d", "xw": "rig, fixed girder ends"}


def connection(conn):
    """Connection file data/connections/<conn>.json (conn with the p_ prefix), or None."""
    f = os.path.join(ROOT, "data", "connections", conn + ".json")
    return json.load(open(f)) if os.path.exists(f) else None


def rows():
    out = []
    for f in sorted(glob.glob(os.path.join(ROOT, "models", "p_*", "*_summary.json"))):
        run = os.path.basename(os.path.dirname(f))
        conn, path = run.rsplit("_", 1)
        c = connection(conn)
        if path not in PATHS or c is None or "design" not in c:
            continue
        s = json.load(open(f))
        # a run that stopped early is replaced by its re-run with the weld end trim (weld_end_trim = 5 mm), if any
        trim = os.path.join(ROOT, "models", run + "_tr5", run + "_tr5_summary.json")
        trimmed = False
        if not s.get("complete", True) and os.path.exists(trim):
            s, trimmed = json.load(open(trim)), True
        Rf = c["design"]["R_f_kN"]
        web = (s.get("web_V_at") or {})
        out.append(dict(connection=conn[2:], path=path, weld_end_trim=trimmed, governing_check=c["design"]["governing_check"],
                        R_f=Rf, R_FE=s["R_FE"], mode=s.get("R_FE_mode", ""),
                        lower_bound=s.get("R_FE_lower_bound", s.get("R_FE_mode", "").startswith("no fracture")), R_FE_over_R_f=s["R_FE"] / Rf,
                        web_3mm=web.get("3mm"), web_5mm=web.get("5mm"), web_10mm=web.get("10mm"),
                        web_5mm_over_R_f=(web["5mm"] / Rf) if web.get("5mm") else None))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=os.path.join(ROOT, "results", "table_design_vs_fe.csv"))
    a = ap.parse_args()
    rs = rows()
    fmt = lambda v, p=0: "-" if v is None else f"{v:.{p}f}"
    print(f"{'connection':28s} {'path':4s} {'R_f':>5s} {'R_FE':>5s} {'ratio':>7s} {'web5':>5s} {'ratio':>5s}  governing check")
    for r in rs:
        print(f"{r['connection']:28s} {r['path']:4s} {fmt(r['R_f']):>5s} {fmt(r['R_FE']):>5s} "
              f"{('>=' if r['lower_bound'] else '') + fmt(r['R_FE_over_R_f'], 2):>7s} {fmt(r['web_5mm']):>5s} {fmt(r['web_5mm_over_R_f'], 2):>5s}  "
              f"{r['governing_check']}")
    if rs:
        os.makedirs(os.path.dirname(a.csv), exist_ok=True)
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rs[0]))
            w.writeheader()
            w.writerows(rs)
        print(f"-> {a.csv}")
