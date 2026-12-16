"""Data file of the static results explorer (docs/index.html): every stored run, the test curves and R_f.

    .venv/bin/python src/build_explorer.py        -> docs/explorer_data.js

Reads only stored results (models/<run>/params.json, <run>_summary.json, <run>_vtheta.csv), the connection and
specimen files (data/connections, data/specimens) and the digitized test curves (data/tests). The output is a
plain script that sets window.EXPLORER_DATA, so the page also works when opened without a web server.
"""
import csv
import glob
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "docs", "explorer_data.js")
MAX_PTS = 250
# path-matched runs shown in the paper (validation figure)
PAPER_RUNS = {"c1_wm", "c2_wm2", "c2_wx", "c9f_wm2", "m1_wm3", "m2_wm"}
CITE = {
    "hertz": "Hertz, J. (2014). Testing of extended shear tab connections subjected to shear. "
             "M.Eng. thesis, McGill University, Montreal.",
    "goldstein": "Goldstein Apt, N. (2015). Testing of extended shear tab and coped beam-to-girder connections "
                 "subject to shear loading. M.Eng. thesis, McGill University, Montreal.",
    "marosi": "Marosi, M. (2011). Behaviour of single and double row bolted shear tab connections and weld "
              "retrofits. M.Eng. thesis, McGill University, Montreal.",
}


def sig(x, n=5):
    return None if x is None or x != x else float(f"{x:.{n}g}")


def thin(pts, n=MAX_PTS):
    if len(pts) <= n:
        return pts
    step = (len(pts) - 1) / (n - 1)
    return [pts[round(i * step)] for i in range(n)]


def read_curve(path, xk, yk):
    with open(path) as f:
        rows = list(csv.DictReader(r for r in f if not r.startswith("#")))
    out = []
    for r in rows:
        try:
            x, y = float(r[xk]), float(r[yk])
        except (ValueError, KeyError):
            continue
        if x == x and y == y:
            out.append((x, y))
    return out


def loading(run, prm):
    """Short description of the loading and model options of a run."""
    p, c = prm["params"], prm["conn"]
    parts = []
    if "Rult" not in prm:
        parts.append("solid bolts with contact (gen_sheartab)")
    if p.get("T_roller"):
        parts.append(f"building: simply supported beam, L = {p['x_T'] / c['beam']['d']:.0f} d")
    elif p.get("path"):
        parts.append("rig: actuator path matched to the test")
    elif p.get("uC2"):
        parts.append(f"rig: uC = {p['uC']:g}, uT = {p['uT']:g}, then uC to {p['uC2']:g} mm")
    elif "uC" in p:
        parts.append(f"rig: uC = {p['uC']:g}, uT = {p['uT']:g} mm")
    else:
        parts.append("rig (early trial run)")
    if "Rult" in prm:
        parts.append("weld springs" if p.get("weld_spring") else "rigid weld tie")
    if p.get("weld_end_trim"):
        parts.append(f"weld end trim {p['weld_end_trim']:g} mm")
    if p.get("weld_fu_factor", 1.0) != 1.0:
        parts.append(f"weld strength x {p['weld_fu_factor']:g}")
    if p.get("slab") or p.get("slab_top") or p.get("slab_bot"):
        parts.append("slab restraint" + (f" k = {p['k_slab']:g} N/mm" if p.get("k_slab") else ""))
    if p.get("k_twist"):
        parts.append(f"girder twist spring {p['k_twist']:g} kN m/rad")
    if p.get("imp"):
        parts.append(f"tab imperfection {p['imp']:g} mm")
    if p.get("mu", 0.3) != 0.3:
        parts.append(f"friction mu = {p['mu']:g}")
    if p.get("h_fine", 7.0) != 7.0:
        parts.append(f"mesh h = {p['h_fine']:g} mm")
    if p.get("Rult"):
        parts.append(f"bolt Rult = {p['Rult'] / 1e3:g} kN")
    return "; ".join(parts)


def main():
    conns, groups = {}, {}
    for f in sorted(glob.glob(os.path.join(ROOT, "data", "connections", "p_*.json"))):
        c = json.load(open(f))
        cid = os.path.basename(f)[:-5]
        conns[c["name"]] = cid
        groups[cid] = dict(id=cid, kind="parametric", name=c["name"], girder_tw=c["girder"]["tw"],
                           R_f=sig(c["design"]["R_f_kN"]), governing=c["design"]["governing_check"], runs=[], tests=[])
    for f in sorted(glob.glob(os.path.join(ROOT, "data", "specimens", "*.json"))):
        c = json.load(open(f))
        sid = os.path.basename(f)[:-5]
        conns[c["name"]] = sid
        tests = []
        for t in sorted(glob.glob(os.path.join(ROOT, "data", "tests", sid + "*_vtheta.csv"))):
            tid = os.path.basename(t)[: -len("_vtheta.csv")]
            src = "goldstein" if tid.endswith("_ga") or tid.startswith("goldstein") else tid.split("_")[0]
            tests.append(dict(id=tid, source=CITE[src], curve=[(sig(x), sig(y)) for x, y in read_curve(t, "theta_rad", "V_kN")]))
        groups[sid] = dict(id=sid, kind="test", name=c["name"], source=c.get("source", ""),
                           support=c.get("support", "girder"), tests=tests, runs=[],
                           events=[e for e in c.get("test", {}).get("events", []) if e[0] is not None])
    for d in sorted(glob.glob(os.path.join(ROOT, "models", "*", "params.json"))):
        run = os.path.basename(os.path.dirname(d))
        vt = os.path.join(os.path.dirname(d), run + "_vtheta.csv")
        if not os.path.exists(vt):
            continue
        prm = json.load(open(d))
        gid = conns.get(prm["conn"].get("name"))
        if gid is None:
            print("no connection or specimen file for", run)
            continue
        sp = os.path.join(os.path.dirname(d), run + "_summary.json")
        s = json.load(open(sp)) if os.path.exists(sp) else {}
        curve = [(sig(x), sig(y)) for x, y in read_curve(vt, "theta_conn", "V_kN")]
        web = [(sig(v), sig(w)) for v, w in s.get("web_deflection", [])]
        groups[gid]["runs"].append(dict(
            id=run, loading=loading(run, prm), paper=run in PAPER_RUNS, curve=thin(curve), web=thin(web),
            R_FE=sig(s.get("R_FE")), R_FE_mode=s.get("R_FE_mode"), lower=s.get("R_FE_lower_bound"),
            complete=s.get("complete"), web_V_at={k: sig(v) for k, v in (s.get("web_V_at") or {}).items()},
            V_max=sig(s.get("V_max")), weld_tearing_onset=sig(s.get("weld_tearing_onset")),
            bolt_fracture=sig(s.get("bolt_fracture")), weld_group_fracture=sig(s.get("weld_group_fracture"))))
    data = dict(groups=[g for g in groups.values() if g["runs"] or g["tests"]])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("// generated by src/build_explorer.py from the stored results; do not edit\n")
        f.write("window.EXPLORER_DATA = ")
        json.dump(data, f, separators=(",", ":"))
        f.write(";\n")
    n = sum(len(g["runs"]) for g in data["groups"])
    print(f"{OUT}: {len(data['groups'])} connections/specimens, {n} runs, {os.path.getsize(OUT) / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
