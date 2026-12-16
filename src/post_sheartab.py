"""Post-process a gen_sheartab run: connection shear and rotation history.

    .venv/bin/python src/post_sheartab.py models/c6a/c6a
Writes <run>_vtheta.csv with, per output increment of step 2:
  uz (mm, at the compression actuator), V (kN, connection shear = C - T), theta_beam (rad, slope of the beam web
  centre line 50-150 mm beyond the beam end), theta_girder (rad, rotation of the girder top flange
  about the girder axis, where the tests had their inclinometer), theta_conn = theta_beam - theta_girder (as measured in the tests by
  inclinometers on beam and girder), bolt group force on the shear planes (kN).
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import datread  # noqa: E402
import frd  # noqa: E402


WELD_GROUP_FRAC = 1.0 / 3.0     # weld group fracture (R_FE weld limit): fracture deformation over this part of the
                                # weld length, both sides; Hertz c1 298 vs capacity 317 kN, c2 211 vs peak 240,
                                # Marosi T2 not reached (test weld fracture after the peak)
WELD_ONSET_FRAC = 0.10          # onset of weld tearing: c1 265 vs 265 kN, c2 198 vs 200

def main(run):
    prm = json.load(open(os.path.join(os.path.dirname(run), "params.json")))
    c, p, lay = prm["conn"], prm["params"], prm["layout"]
    column = c.get("support") == "column"
    G, B = (c.get("girder") or dict(d=0.0, bf=0.0, tf=0.0, tw=0.0)), c["beam"]
    tp = c["tp"]
    coords, blocks = frd.read_frd(run + ".frd")
    ids = np.array(sorted(coords))
    X = np.array([coords[i] for i in ids])
    z_mid = -c.get("beam_offset", 0.0) - B["d"] / 2
    yw = tp + B["tw"] / 2
    # beam web centre line nodes (two stations) and girder web centre nodes at tab top / bottom
    def near(pt, tol):
        d = np.linalg.norm(X - np.array(pt), axis=1)
        sel = ids[d < tol]
        return sel if len(sel) else ids[[np.argmin(d)]]
    xb1, xb2 = lay["x_beam"] + 50, lay["x_beam"] + 150
    nb1, nb2 = near((xb1, yw, z_mid), 6), near((xb2, yw, z_mid), 6)
    # girder rotation as measured in the tests: inclinometer on top of the girder flange (Hertz 2014)
    xg = 0.4 * G["bf"]
    ng1, ng2 = near((-xg, tp / 2, 0.0), 8), near((xg, tp / 2, 0.0), 8)
    # shear tab rotation (inclinometer on the tab face): x-displacement gradient over the tab depth,
    # midway between the weld and the first bolt column, on the free face y = 0
    xt = (lay["tab"]["x0"] + lay["xs"][0]) / 2
    nt1, nt2 = near((xt, 0.0, lay["tab"]["z1"] - 5), 6), near((xt, 0.0, lay["tab"]["z0"] + 5), 6)
    dzt = (lay["tab"]["z1"] - 5) - (lay["tab"]["z0"] + 5)

    r = datread.read_dat(run + ".dat")
    first = lambda v: list(v.values())[0]
    U = {round(t, 6): first(v) for s, t, v in datread.series(r, "U", "REFN", lambda v: v)}
    RF = {round(t, 6): first(v) for s, t, v in datread.series(r, "RF", "REFN", lambda v: v)}
    RFC = {round(t, 6): first(v) for s, t, v in datread.series(r, "RF", "REFC", lambda v: v)}
    UC = {round(t, 6): first(v) for s, t, v in datread.series(r, "U", "REFC", lambda v: v)}
    SOF = {round(t, 6): v["F"] for s, t, v in datread.series(r, "SOF", "SHEAR_PLANES", lambda v: v)}

    rows = []
    t0 = 1.0 if "Rult" not in prm else 0.0          # solid-bolt model: loading is step 2 (t > 1)
    for b in blocks:
        if b["name"] != "DISP" or b["time"] <= t0 + 1e-9:
            continue
        t = round(b["time"], 6)
        d = dict(zip(b["ids"], b["vals"][:, :3]))
        m = lambda ns, k: np.mean([d[n][k] for n in ns])
        th_b = -(m(nb2, 2) - m(nb1, 2)) / (xb2 - xb1)          # beam slope (down away from girder > 0)
        th_g = 0.0 if column else -(m(ng2, 2) - m(ng1, 2)) / (2 * xg)   # girder top flange, same sign as the beam
        th_t = (m(nt1, 0) - m(nt2, 0)) / dzt                  # tab (rotation about y: u_x = theta z)
        key = min(U, key=lambda k: abs(k - t)) if U else None
        uz = UC[key][2] if key is not None else np.nan          # compression actuator displacement
        V = -(RF[key][2] + RFC[key][2]) / 1e3 if key is not None else np.nan   # V = C - T (girder reaction)
        F = SOF.get(key, [np.nan] * 3)
        rows.append((t, uz, V, th_b, th_g, th_b - th_g, np.hypot(F[0], F[2]) / 1e3, th_t, th_t - th_g))
    # first yielding (nodal equivalent plastic strain > eps_y_ev) per component, with the V at that time
    eps_ev = 2e-4
    Gd, Gt, Gtw = G["d"], G["tf"], G["tw"]
    zones = {} if column else {
        "girder web": lambda x: (abs(x[:, 0]) <= Gtw / 2 + 1e-3) & (x[:, 2] < -Gt - 1e-3) & (x[:, 2] > -Gd + Gt + 1e-3),
        "girder top flange": lambda x: (x[:, 2] >= -Gt - 1e-3) & (abs(x[:, 1]) <= p["Lg_half"]),
        "tab": lambda x: (x[:, 0] > Gtw / 2 + 1e-3) & (x[:, 0] < lay["tab"]["x1"] + 1e-3) & (x[:, 1] >= -1e-3) & (x[:, 1] <= tp + 1e-3)
                         & (x[:, 2] <= lay["tab"]["z1"] + 1e-3) & (x[:, 2] >= lay["tab"]["z0"] - 1e-3),
    }
    zones.update({
        "beam web": lambda x: (x[:, 0] > lay["x_beam"] - 1e-3) & (x[:, 1] > tp + 1e-3) & (x[:, 1] < tp + B["tw"] + 1e-3)
                              & (x[:, 0] < p["x_C"] - p["patch"]),
    })
    if "tab" not in zones:
        zones["tab"] = lambda x: (x[:, 0] > 1e-3) & (x[:, 0] < lay["tab"]["x1"] + 1e-3) & (x[:, 1] >= -1e-3) & (x[:, 1] <= tp + 1e-3) \
                                 & (x[:, 2] <= lay["tab"]["z1"] + 1e-3) & (x[:, 2] >= lay["tab"]["z0"] - 1e-3)
    masks = {k: np.isin(ids, ids[f(X)]) for k, f in zones.items()}
    Vt = {r[0]: r[2] for r in rows}
    first = {}
    for b in blocks:
        if b["name"] != "PE" or round(b["time"], 6) not in Vt:
            continue
        pe = dict(zip(b["ids"], b["vals"][:, 0]))
        for k, msk in masks.items():
            if k in first:
                continue
            vals = np.array([pe.get(i, 0.0) for i in ids[msk]])
            if vals.size and vals.max() > eps_ev:
                first[k] = (round(b["time"], 6), Vt[round(b["time"], 6)])
    # virtual strain gauges at the Hertz (2014) girder gauge positions: stress component reaching Fy
    Fy_g = c["mat"].get("girder", c["mat"]["tab"])[0]
    def surf_node(pt):
        return int(ids[np.argmin(np.linalg.norm(X - np.array(pt), axis=1))])
    gauges = {} if column else {
        "SG15 girder web back face, opposite tab bottom (vertical)": (surf_node((-Gtw / 2, tp / 2, lay["tab"]["z0"])), 2),
        "SG13 girder top flange, tab side (transverse)": (surf_node((0.45 * G["bf"], tp / 2, 0.0)), 0),
    }
    gfirst = {}
    # strain gauges read strain: yield when |eps| >= Fy/E (total strain, if written); else stress >= Fy
    have_e = any(b["name"] == "TOSTRAIN" for b in blocks)
    key_b, lim, unit = ("TOSTRAIN", Fy_g / 200000.0, "strain") if have_e else ("STRESS", Fy_g, "MPa")
    for b in blocks:
        if b["name"] != key_b or round(b["time"], 6) not in Vt:
            continue
        sd = dict(zip(b["ids"], b["vals"][:, :6]))
        for k, (n, comp) in gauges.items():
            if k not in gfirst and abs(sd[n][comp]) >= lim:
                gfirst[k] = (round(b["time"], 6), Vt[round(b["time"], 6)], sd[n][comp])
    # spring-bolt models: relative bolt deformation and force per bolt (from the spring law)
    bolt_ev = {}
    if "Rult" in prm:
        import math
        UB = {round(t, 6): v for s_, t, v in datread.series(r, "U", "BOLTREF", lambda v: v)}
        pp = prm["params"]
        dmax = pp["d_max"]
        for t in sorted(UB):
            if t not in Vt:
                continue
            rel = []
            for bb in prm["bolts"]:
                ua, ub = np.array(UB[t][bb["A"]]), np.array(UB[t][bb["B"]])
                rel.append(math.hypot(ub[0] - ua[0], ub[2] - ua[2]))
            mx = max(rel)
            bolt_ev.setdefault("max_rel", []).append((t, Vt[t], mx))
            if mx >= dmax and "fracture" not in bolt_ev:
                bolt_ev["fracture"] = (t, Vt[t], mx)
    # weld springs: deformation of each band/side (support relative to tab); fracture when the resultant
    # reaches delta_u at its angle to the weld axis (AISC 360 J2.4); compression normal to the face is bearing
    weld_ev = {}
    if prm.get("welds"):
        import math
        import weld as weldlaw
        UW = {round(t, 6): v for s_, t, v in datread.series(r, "U", "WELDREF", lambda v: v)}
        D = prm["weld_spec"]["D"]
        total_len = sum(g["L"] for g in prm["welds"])          # both sides
        for t in sorted(UW):
            if t not in Vt:
                continue
            worst, broken = (0.0, None), 0.0
            for g in prm["welds"]:
                d = np.array(UW[t][g["B"]]) - np.array(UW[t][g["A"]])
                tr = math.hypot(min(d[0], 0.0), d[1])          # tab pulled off the face, and across the weld
                lo = abs(d[2])
                res = math.hypot(tr, lo)
                if res <= 0:
                    continue
                th = math.degrees(math.atan2(tr, lo))
                ratio = res / weldlaw.law_constants(th, D)[1]
                if ratio >= 1.0:
                    broken += g["L"]
                if ratio > worst[0]:
                    worst = (ratio, g["z"])
            frac = broken / total_len
            weld_ev.setdefault("max_ratio", []).append((t, Vt[t], worst[0], worst[1]))
            weld_ev.setdefault("broken_frac", []).append((t, Vt[t], frac))
            if frac >= WELD_ONSET_FRAC and "onset" not in weld_ev:
                weld_ev["onset"] = (t, Vt[t], frac)
            if frac >= WELD_GROUP_FRAC and "group" not in weld_ev:
                weld_ev["group"] = (t, Vt[t], frac)
            if worst[0] >= 1.0 and "fracture" not in weld_ev:
                weld_ev["fracture"] = (t, Vt[t], worst[0], worst[1])
    # tab gross shear yielding: plastic strain over >= 90 % of a vertical cut midway between weld and bolts
    xcut = (lay["tab"]["x0"] + lay["xs"][0]) / 2
    cut = (np.abs(X[:, 0] - xcut) < p["h_fine"] * 0.6) & (X[:, 1] >= -1e-3) & (X[:, 1] <= tp + 1e-3) \
          & (X[:, 2] <= lay["tab"]["z1"]) & (X[:, 2] >= lay["tab"]["z0"])
    zc = X[cut, 2]
    tabcut = {}
    for b in blocks:
        if b["name"] != "PE" or round(b["time"], 6) not in Vt:
            continue
        pe = dict(zip(b["ids"], b["vals"][:, 0]))
        v = np.array([pe.get(i, 0.0) for i in ids[cut]])
        yl = zc[v > eps_ev]
        frac = (yl.max() - yl.min()) / (lay["tab"]["z1"] - lay["tab"]["z0"]) if yl.size > 1 else 0.0
        if frac >= 0.9 and not tabcut:
            tabcut = dict(t=round(b["time"], 6), V=Vt[round(b["time"], 6)])
    # column support: weld-line force per unit length from the fixed weld-face reactions (sum over the
    # tab thickness in 10 mm bands along the weld), max over the weld, per output time
    weld = []
    if column:
        RFn = {round(t, 6): v for s_, t, v in datread.series(r, "RF", "GFIX", lambda v: v) if len(v) > 10}
        wB = {g["B"]: g for g in prm.get("welds") or []}      # weld springs: reactions at the fixed support nodes
        for t in sorted(RFn):
            if t not in Vt:
                continue
            if wB:       # weld springs: see the weld deformation ratio below (reactions of MPC nodes print as 0)
                continue
            zz = np.array([coords[n][2] for n in RFn[t]])
            F = np.array(list(RFn[t].values()))
            bands = np.floor((zz - zz.min()) / 10.0)
            q = [np.linalg.norm(F[bands == k].sum(axis=0)) / 10.0 for k in np.unique(bands)]
            weld.append((t, Vt[t], max(q)))
    # girder web out-of-plane deflection at the tab bottom, relative to the web at the top-flange junction
    web_lim = 5.0
    webdef, web_ev = [], None
    if not column:
        nw1 = near((-G["tw"] / 2, tp / 2, lay["tab"]["z0"]), 6)
        nw0 = near((-G["tw"] / 2, tp / 2, -G["tf"]), 6)
        for b in blocks:
            if b["name"] != "DISP" or round(b["time"], 6) not in Vt:
                continue
            d = dict(zip(b["ids"], b["vals"][:, :3]))
            dw = abs(np.mean([d[n][0] for n in nw1]) - np.mean([d[n][0] for n in nw0]))
            webdef.append((round(b["time"], 6), Vt[round(b["time"], 6)], dw))
            if web_ev is None and dw >= web_lim:
                web_ev = (round(b["time"], 6), Vt[round(b["time"], 6)], dw)
    out = run + "_vtheta.csv"
    with open(out, "w") as f:
        f.write("time,uz_mm,V_kN,theta_beam,theta_girder,theta_conn,bolt_group_shear_kN,theta_tab,theta_web_rel\n")
        for row in rows:
            f.write(",".join(f"{x:.6g}" for x in row) + "\n")
    print(out)
    for k in zones:
        print(f"first yield ({k}): " + (f"V = {first[k][1]:.1f} kN (t = {first[k][0]})" if k in first else "not reached"))
    for k in gauges:
        print(f"gauge {k}: " + (f"yield ({unit}) at V = {gfirst[k][1]:.1f} kN (t = {gfirst[k][0]}, value {gfirst[k][2]:.4g})" if k in gfirst else "not yielded"))
    if bolt_ev:
        t_, V_, mx = bolt_ev["max_rel"][-1]
        print(f"bolts: max relative deformation {mx:.2f} mm at V = {V_:.1f} kN (end); "
              + (f"C-K fracture deformation {pp['d_max']:.1f} mm reached at V = {bolt_ev['fracture'][1]:.1f} kN"
                 if "fracture" in bolt_ev else "C-K fracture deformation not reached"))
    print("tab gross shear yield (90 % of the cut): " + (f"V = {tabcut['V']:.1f} kN" if tabcut else "not reached"))
    if weld:
        t_, V_, q_ = max(weld, key=lambda w: w[2])
        print(f"weld line: max force per length {q_:.0f} N/mm (at V = {V_:.1f} kN)")
    if weld_ev:
        t_, V_, r_, z_ = weld_ev["max_ratio"][-1]
        print(f"weld: max deformation / delta_u {r_:.2f} at V = {V_:.1f} kN (end, band z = {z_:.0f} mm); "
              + (f"fracture deformation reached at V = {weld_ev['fracture'][1]:.1f} kN (z = {weld_ev['fracture'][3]:.0f} mm)"
                 if "fracture" in weld_ev else "fracture deformation not reached"))
        print(f"weld tearing onset ({WELD_ONSET_FRAC:.2f} of the length): "
              + (f"V = {weld_ev['onset'][1]:.1f} kN" if "onset" in weld_ev else "not reached"))
        print(f"weld group: fracture deformation over {WELD_GROUP_FRAC:.2f} of the weld length "
              + (f"at V = {weld_ev['group'][1]:.1f} kN" if "group" in weld_ev else "not reached")
              + f" (max {max(f_[2] for f_ in weld_ev['broken_frac']):.2f})")
    if webdef:
        print(f"girder web deflection at tab bottom: max {max(w[2] for w in webdef):.2f} mm; "
              + (f"{web_lim:.0f} mm reached at V = {web_ev[1]:.1f} kN" if web_ev else f"{web_lim:.0f} mm not reached"))
    # R_FE: strength / fracture modes only, capped by the largest shear the beam delivered;
    # girder web deflection is a separate deformation measure (shear at 3 / 5 / 10 mm), not a limit in R_FE
    cands = [x for x in ((bolt_ev.get("fracture") or [None, None])[1] if bolt_ev else None,
                         (weld_ev.get("group") or [None, None])[1] if weld_ev else None) if x]
    V_cap = max(r_[2] for r_ in rows) if rows else None
    complete = bool(rows) and rows[-1][0] >= 0.999          # the solver reached the end of the loading
    if cands:
        R_FE, R_FE_mode, lower = min(cands), "fracture", False
    else:
        # no fracture: end of the stroke, beam hinge or a run that stopped early: reported
        # as a lower bound, ">="
        R_FE, lower = V_cap, True
        R_FE_mode = "no fracture (largest shear reached)" if complete else "solver stopped (largest shear reached)"
    web_at = {f"{lim:g}mm": next((w[1] for w in webdef if w[2] >= lim), None) for lim in (3.0, 5.0, 10.0)}
    print(f"R_FE = {'>= ' if lower else ''}{R_FE:.1f} kN ({R_FE_mode}); girder web deflection 3 / 5 / 10 mm at V = "
          + " / ".join("-" if v is None else f"{v:.0f}" for v in web_at.values()) + " kN" if R_FE else "R_FE: no data")
    summ = dict(complete=complete, web_deflection=[(w[1], w[2]) for w in webdef],
                bolt_max_rel=[(b_[1], b_[2]) for b_ in bolt_ev.get("max_rel", [])] if bolt_ev else [],
                R_FE=R_FE, R_FE_mode=R_FE_mode, R_FE_lower_bound=lower, web_V_at=web_at, web_deflection_limit_V=web_ev[1] if web_ev else None,
                web_deflection_max=max((w[2] for w in webdef), default=None), weld_max_N_per_mm=[(w[1], w[2]) for w in weld], first_yield={k: v[1] for k, v in first.items()}, gauges={k: v[1] for k, v in gfirst.items()},
                weld_ratio=[(w_[1], w_[2]) for w_ in weld_ev.get("max_ratio", [])],
                weld_fracture=weld_ev.get("fracture", [None, None])[1] if weld_ev else None,
                weld_group_fracture=weld_ev.get("group", [None, None])[1] if weld_ev else None,
                weld_tearing_onset=weld_ev.get("onset", [None, None])[1] if weld_ev else None,
                weld_broken_frac=[(f_[1], f_[2]) for f_ in weld_ev.get("broken_frac", [])],
                bolt_fracture=bolt_ev.get("fracture", [None, None])[1] if bolt_ev else None,
                tab_gross_shear_yield=tabcut.get("V"), V_end=rows[-1][2] if rows else None,
                theta_end=rows[-1][5] if rows else None, V_max=max(r_[2] for r_ in rows) if rows else None)
    json.dump(summ, open(run + "_summary.json", "w"), indent=1)
    for row in rows:
        print("t=%.4f uz=%7.2f V=%7.1f kN  th_b=%.4f th_g=%.4f th_conn=%.4f  bolts=%.1f kN  th_tab=%.4f web_rel=%.4f" % row)


if __name__ == "__main__":
    main(sys.argv[1])
