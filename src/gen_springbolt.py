"""Beam-to-girder unstiffened extended shear tab with SPRING bolts (component-based FE).

Plates and members (girder, tab, beam) are C3D10 solids as in gen_sheartab.py; each bolt is a set of
springs between the tab hole and the beam-web hole:
  * each hole surface is tied to its own reference node by a distributing coupling (DCOUP3D);
  * between the two reference nodes, three SPRINGA elements act in x, y and z. Each spring runs from a
    copy of the tab-hole node to a copy of the web-hole node placed L_far away along the spring
    direction (copies tied by *EQUATION), so its elongation is the relative web-to-tab displacement in
    that direction (the SPRINGA + far-node technique; SPRING1/2 nonlinear
    tangents are unreliable in CalculiX 2.21).
  * in-plane (x, z) law: friction (slip force mu*T_snug, reached at d_slip) + hole clearance + bearing
    by the Crawford-Kulak curve R = Rult (1 - exp(-mu_ck * delta))^lambda (mu_ck = 10 /in, lambda = 0.55),
    the bolt load-deformation law behind the instantaneous-centre method of CSA S16 / CISC.
    Bolts start in bearing downwards (web moving down relative to the tab bears at once); upwards the
    full relative clearance 2(dh - d)/2 applies; horizontally +-(dh - d) relative clearance.
  * y (bolt axis): stiff linear spring (clamp).
No contact, no pretension step: one loading step with the McGill two-actuator arrangement.

    .venv/bin/python src/gen_springbolt.py models/s6a/s6a.inp --conn data/specimens/hertz_c6.json [--set k=v]
"""
import argparse
import json
import math
import os
import sys

import gmsh
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import fem  # noqa: E402
from gen_sheartab import layout, wsection  # noqa: E402
import weld  # noqa: E402

P = dict(
    Lg_half=525.0, x_C=500.0, x_T=3500.0, patch=50.0,
    k_twist=0.0,                            # girder end torsional spring per end (kN m/rad); 0 = ends fixed
    uC=-8.0, uT=-44.0,
    T_roller=0,                             # 1: x free at the tension actuator / far support (roller); 0: pinned
    path="",                                # piecewise actuator path "uC,uT;uC,uT;..." (mm) from (0, 0), time
                                            # proportional to the distance travelled; overrides uC, uT, uC2
    uC2=0.0,                                # optional 2nd phase: C pushed on to uC2 with T held (0 = none)
    h_fine=7.0, h_far=50.0,
    mu=0.30, T_snug=10.6e3, d_slip=0.1,     # friction per bolt: slip at mu*T_snug after d_slip (mm)
    Rult=0.0,                               # bolt ultimate shear (N); 0 -> 0.6 Fu Ab (x0.7 if threads)
    mu_ck=10.0 / 25.4, lam=0.55, d_max=0.34 * 25.4,
    gx=-1.0,                                # horizontal relative clearance (mm); <0 -> dh - d
    k_axial=1.0e5,                          # bolt axial (clamp) spring (N/mm)
    slab=0,                                 # shorthand for the pseudo-slab of Goldstein Apt (2015): 1 -> slab_top=1,
                                            # slab_bot=1; 2 -> slab_top=2, slab_bot=1
    slab_top=0,                             # girder top flange, top face: 1 = x held (slab diaphragm); 2 = x and z
                                            # held (composite slab: no flange tilt, no local lift)
    slab_bot=0,                             # girder bottom flange, bottom face: 1 = x held
    k_slab=0.0,                             # slab restraint stiffness in x, total per flange (N/mm): 0 = rigid
                                            # (fixed boundary); > 0 = linear springs shared by the restrained nodes
    slab_len=0.0,                           # length of the slab restraint along the girder, centred on the tab
                                            # (mm); 0 = whole segment (6J: HSS 203 mm wide)
    imp=0.0,                                # tab out-of-plane imperfection (mm at the bottom edge); <0 -> L/500
    L_far=1.0e4,
    weld_spring=0,                          # 1: tab-to-support weld as springs (weld.py); 0: rigid tie
    weld_band=10.0,                         # target band length along the weld (mm)
    weld_end_trim=0.0,                      # weld coupling stops this far (mm) short of the tab top and bottom
                                            # edges (weld end crater; avoids the corner singularity)
    eps_sh=0.015,                           # end of the yield plateau (engineering strain), all steels
    hard_end=0.10,                          # hardening beyond the engineering Fu strain: true-stress slope as a
                                            # fraction of Fu per unit true strain (shear does not neck; sensitivity)
    weld_fu_factor=1.0,                     # weld metal strength / nominal Xu (sensitivity: actual weld overstrength)
    weld_post_rise=0.001,                   # weld spring force rise from delta_u to 100 delta_u (solver tangent)
    k_weld_c=1.0e6,                         # bearing stiffness of the tab end in compression, per band (N/mm)
    inc0=0.005, incmax=0.02, frq=1,
)


def ck(delta, Rult, mu_ck, lam):
    return Rult * (1.0 - math.exp(-mu_ck * delta)) ** lam


def shear_law(p, Rult, g_neg, g_pos):
    """(force, elongation) table: elongation = web displacement relative to tab along the axis."""
    Fs, ks = p["mu"] * p["T_snug"], p["mu"] * p["T_snug"] / p["d_slip"]

    def F(d):
        a, g = abs(d), (g_pos if d > 0 else g_neg)
        f = min(ks * a, Fs)
        if a > g:
            f += ck(a - g, Rult, p["mu_ck"], p["lam"])
        return math.copysign(f, d)

    pts = {0.0}
    for g in (g_neg, g_pos):
        for d in (0.02, 0.05, p["d_slip"], 0.2):
            pts.update({d, d + g})
        for d in np.geomspace(0.01, 3 * p["d_max"], 30):
            pts.add(g + d)
    pos = sorted(x for x in pts if x > 0)
    neg = sorted(-x for x in pts if x > 0)
    tab = [(F(d), d) for d in neg + [0.0] + pos]
    # extend beyond the table with a small positive slope (CalculiX extrapolates with constant force)
    big = 200.0
    tab = [(tab[0][0] - 1.0 * big, -big)] + tab + [(tab[-1][0] + 1.0 * big, big)]
    return tab


def build(c, p):
    column = c.get("support") == "column"
    G, B = (c.get("girder") or dict(tw=0.0)), c["beam"]
    tp, twb = c["tp"], B["tw"]
    xs, zs, tab, x_beam = layout(c)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("springbolt")
    occ = gmsh.model.occ
    girder = [] if column else wsection(occ, -p["Lg_half"], p["Lg_half"], 0.0, 0.0, G["d"], G["bf"], G["tf"], G["tw"], "y")
    T = occ.addBox(tab["x0"], 0, tab["z0"], tab["x1"] - tab["x0"], tp, tab["z1"] - tab["z0"])
    beam = wsection(occ, x_beam, p["x_T"], tp + twb / 2, -c.get("beam_offset", 0.0),
                    B["d"], B["bf"], B["tf"], B["tw"], "x")
    ht, hb = [], []
    for x in xs:
        for z in zs:
            ht.append((3, occ.addCylinder(x, -1, z, 0, tp + 2, 0, c["hole"] / 2)))
            hb.append((3, occ.addCylinder(x, tp - 1, z, 0, twb + 2, 0, c["hole"] / 2)))
    T = occ.cut([(3, T)], ht)[0][0][1]
    beam_v = [t for _, t in occ.cut(beam, hb)[0]]
    girder_v = [t for _, t in girder]
    occ.synchronize()

    f = gmsh.model.mesh.field
    box = f.add("Box")
    f.setNumber(box, "VIn", p["h_fine"])
    f.setNumber(box, "VOut", p["h_far"])
    f.setNumber(box, "XMin", -G["tw"] / 2 - 5)
    f.setNumber(box, "XMax", tab["x1"] + 30)
    f.setNumber(box, "YMin", -20)
    f.setNumber(box, "YMax", tp + twb + 20)
    f.setNumber(box, "ZMin", tab["z0"] - 30)
    f.setNumber(box, "ZMax", tab["z1"] + 30)
    f.setNumber(box, "Thickness", 150)
    f.setAsBackgroundMesh(box)
    for k, v in (("MeshSizeExtendFromBoundary", 0), ("MeshSizeFromPoints", 0),
                 ("MeshSizeFromCurvature", 0), ("ElementOrder", 2), ("Optimize", 1)):
        gmsh.option.setNumber("Mesh." + k, v)
    gmsh.model.mesh.generate(3)

    m = fem.Mesh()
    if girder_v:
        m.add_part("GIRDER", girder_v)
    m.add_part("TAB", [T])
    m.add_part("BEAM", beam_v)

    tol = 1e-3
    sG, sT, sB = (fem.surfaces_of(girder_v) if girder_v else []), fem.surfaces_of([T]), fem.surfaces_of(beam_v)
    r_h = c["hole"] / 2

    def hole_nodes(surfs, x, z):
        tags = fem.pick(surfs, lambda cm, bb: abs((bb[3] - bb[0]) / 2 - r_h) < 1e-2 and abs((bb[5] - bb[2]) / 2 - r_h) < 1e-2
                        and (bb[4] - bb[1]) > 1.0 and abs((bb[0] + bb[3]) / 2 - x) < 0.5 and abs((bb[2] + bb[5]) / 2 - z) < 0.5)
        if not tags:
            raise RuntimeError(f"hole at x={x}, z={z} not found")
        ids = set()
        for s in tags:
            ntags, _, _ = gmsh.model.mesh.getNodes(2, s, includeBoundary=True)
            ids.update(m.tag2id[int(t)] for t in ntags)
        return sorted(ids)

    bolts = []
    for x in xs:
        for z in zs:
            bolts.append(dict(x=x, z=z, tab=hole_nodes(sT, x, z), web=hole_nodes(sB, x, z)))
    S = {"tab_weld": m.surface("TAB", fem.pick(sT, lambda cm, bb: abs(bb[0] - tab["x0"]) < tol and abs(bb[3] - tab["x0"]) < tol))}
    if not column:
        S["gweb"] = m.surface("GIRDER", fem.pick(sG, lambda cm, bb: abs(bb[0] - G["tw"] / 2) < tol and abs(bb[3] - G["tw"] / 2) < tol))
    if c.get("weld_sides", 1) >= 2:
        # tab also welded to the underside of the girder top flange (Hertz Fig. B-2, section B-B)
        if abs(tab["z1"] + G["tf"]) > 0.01:
            raise RuntimeError(f"2-sided weld needs the tab top at the flange underside (z1 = {tab['z1']}, -tf = {-G['tf']})")
        S["tab_top"] = m.surface("TAB", fem.pick(sT, lambda cm, bb: abs(bb[2] - tab["z1"]) < tol and abs(bb[5] - tab["z1"]) < tol))
        S["gflange_under"] = m.surface("GIRDER", fem.pick(sG, lambda cm, bb: abs(bb[2] + G["tf"]) < tol and abs(bb[5] + G["tf"]) < tol
                                                          and cm[0] > 0))
    X = m.coords()
    if column and p["weld_spring"]:
        gfix = []    # the weld springs are fixed on the column side (written in write())
        gends = {}
    elif column:   # tab welded to a rigid column flange: weld-face nodes fixed (reactions = weld forces)
        gfix = [i for i in m.nodes_of("TAB") if abs(X[i - 1, 0] - tab["x0"]) < tol]
        gends = {}
    else:
        gfix = [i for i in m.nodes_of("GIRDER") if abs(abs(X[i - 1, 1]) - p["Lg_half"]) < tol]
        gends = {sgn: [i for i in gfix if X[i - 1, 1] * sgn > 0] for sgn in (-1, 1)}
    slab = {}
    if not column and (p["slab_top"] or p["slab_bot"]):
        gn = m.nodes_of("GIRDER")
        if p["slab_len"] > 0:
            gn = [i for i in gn if abs(X[i - 1, 1] - tp / 2) <= p["slab_len"] / 2 + tol]
        if p["slab_top"]:
            slab["top"] = [i for i in gn if abs(X[i - 1, 2]) < tol]
        if p["slab_bot"]:
            slab["bot"] = [i for i in gn if abs(X[i - 1, 2] + G["d"]) < tol]
    bn = m.nodes_of("BEAM")
    bend = [i for i in bn if abs(X[i - 1, 0] - p["x_T"]) < tol]
    bC = [i for i in bn if abs(X[i - 1, 0] - p["x_C"]) <= p["patch"] + tol]
    gmsh.finalize()
    return m, S, (gfix, gends), bend, bC, bolts, dict(xs=xs, zs=zs, tab=tab, x_beam=x_beam, slab=slab)


def weld_groups(m, c, p, info):
    """Weld bands and sides: node lists under the weld legs on the tab and on the support (girder web).
    Uses the undeformed (pre-imperfection) coordinates."""
    tb, tp = info["tab"], c["tp"]
    D = c.get("weld", {}).get("D", 6.35)
    tol = 1e-3
    X = m.coords()
    side = lambda y: 0 if y <= tp / 2 else 1
    flange_tied = c.get("weld_sides", 1) >= 2
    tab = {0: [], 1: []}
    for i in m.nodes_of("TAB"):
        x, y, z = X[i - 1]
        if flange_tied and z > tb["z1"] - tol:
            continue     # already tied to the flange underside (2-sided weld): one constraint per node
        if z > tb["z1"] - p["weld_end_trim"] + tol or z < tb["z0"] + p["weld_end_trim"] - tol:
            continue     # weld end trimmed (weld_end_trim)
        if x <= tb["x0"] + D + tol and (abs(x - tb["x0"]) < tol or abs(y) < tol or abs(y - tp) < tol):
            tab[side(y)].append(i)
    sup = {0: [], 1: []}
    if c.get("support") != "column":
        twg = c["girder"]["tw"]
        for i in m.nodes_of("GIRDER"):
            x, y, z = X[i - 1]
            if (abs(x - twg / 2) < tol and -D - tol <= y <= tp + D + tol
                    and tb["z0"] + p["weld_end_trim"] - tol <= z <= tb["z1"] - p["weld_end_trim"] + tol):
                sup[side(y)].append(i)
    zt = {s_: X[np.array(v) - 1, 2] for s_, v in tab.items()}
    zs = {s_: X[np.array(v) - 1, 2] for s_, v in sup.items() if v}
    edges = weld.bands(zt, zs, tb["z0"] + p["weld_end_trim"], tb["z1"] - p["weld_end_trim"], p["weld_band"])
    groups = []
    for k in range(len(edges) - 1):
        for s_ in (0, 1):
            g = dict(band=k, side=s_, z=(edges[k] + edges[k + 1]) / 2, L=edges[k + 1] - edges[k],
                     tab=[i for i in tab[s_] if weld.band_index(edges, X[i - 1, 2]) == k],
                     sup=[i for i in sup[s_] if weld.band_index(edges, X[i - 1, 2]) == k])
            groups.append(g)
    return groups


def write(path, c, p):
    m, S, (gfix, gends), bend, bC, bolts, info = build(c, p)
    wgroups = weld_groups(m, c, p, info) if p["weld_spring"] else []
    if p["imp"]:
        # half-sine bow over the unsupported tab length (weld line to the first bolt column), linear
        # from zero at the top edge to w0 at the bottom (compression) edge
        tb = info["tab"]
        Lu = info["xs"][0] - tb["x0"]
        w0 = Lu / 500.0 if p["imp"] < 0 else p["imp"]
        info["imp_w0"] = w0
        for nid in m.nodes_of("TAB"):
            x, y, z = m.xyz[nid - 1]
            if tb["x0"] <= x <= info["xs"][0]:
                f_ = math.sin(math.pi * (x - tb["x0"]) / Lu) * (tb["z1"] - z) / (tb["z1"] - tb["z0"])
                m.xyz[nid - 1] = (x, y - w0 * f_, z)
    B = c["beam"]
    tp = c["tp"]
    nn = len(m.ids)
    Ab = math.pi / 4 * c["d"] ** 2
    Rult = p["Rult"] or 0.6 * c["mat"]["bolt"][1] * Ab * (0.7 if c.get("threads_in_shear", True) else 1.0)
    g = (c["hole"] - c["d"])
    gx = p["gx"] if p["gx"] >= 0 else g
    laws = {1: shear_law(p, Rult, gx, gx),            # x: symmetric clearance
            3: shear_law(p, Rult, 0.0, 2 * g)}        # z: in bearing downwards, 2 clearances upwards
    z_mid = -c.get("beam_offset", 0.0) - B["d"] / 2
    yw = tp + B["tw"] / 2
    REF, ROT, REFC, ROTC = nn + 1, nn + 2, nn + 3, nn + 4
    extra = [(REF, (p["x_T"], yw, z_mid)), (ROT, (0, 0, 0)), (REFC, (p["x_C"], yw, -c.get("beam_offset", 0.0))), (ROTC, (0, 0, 0))]
    nid = nn + 5
    # girder ends: rigid end sections (25 mm end plates) on torsional springs, if k_twist > 0
    gref = []
    if p["k_twist"] > 0:
        for sgn in (-1, 1):
            gref.append((sgn, nid, nid + 1))
            extra += [(nid, (0.0, sgn * p["Lg_half"], -c["girder"]["d"] / 2)), (nid + 1, (0.0, 0.0, 0.0))]
            nid += 2
    eid = m.next_elem
    dcoup, springs, eqs = [], {1: [], 2: [], 3: []}, []
    for k, b in enumerate(bolts):
        b["A"], b["Bn"] = nid, nid + 1                       # tab-hole and web-hole reference nodes
        extra += [(nid, (b["x"], tp / 2, b["z"])), (nid + 1, (b["x"], tp + B["tw"] / 2, b["z"]))]
        dcoup += [(eid, nid, f"BT{k}"), (eid + 1, nid + 1, f"BW{k}")]
        nid += 2
        eid += 2
        for d in (1, 2, 3):
            e = np.zeros(3)
            e[d - 1] = 1.0
            a, cfar = nid, nid + 1                           # copy of A at A; copy of B at A + L_far e
            pa = np.array((b["x"], tp, b["z"]))
            extra += [(a, tuple(pa)), (cfar, tuple(pa + p["L_far"] * e))]
            eqs += [(a, b["A"]), (cfar, b["Bn"])]
            springs[d].append((eid, a, cfar))
            nid += 2
            eid += 1
    column = c.get("support") == "column"
    wspec = dict(D=6.35, Xu=482.0)
    wspec.update(c.get("weld", {}))
    wspec["Xu"] *= p["weld_fu_factor"]
    wsprings, wfix = {1: [], 2: [], 3: []}, []
    for k, g in enumerate(wgroups):
        y_ = 0.0 if g["side"] == 0 else tp
        x_ = info["tab"]["x0"]
        g["A"], g["B"] = nid, nid + 1
        extra += [(nid, (x_, y_, g["z"])), (nid + 1, (x_, y_, g["z"]))]
        dcoup.append((eid, nid, f"WT{k}"))
        eid += 1
        if column:
            wfix.append(nid + 1)
        else:
            dcoup.append((eid, nid + 1, f"WS{k}"))
            eid += 1
        nid += 2
        for d in (1, 2, 3):
            e = np.zeros(3)
            e[d - 1] = 1.0
            a, cfar = nid, nid + 1
            pa = np.array((x_, y_, g["z"]))
            extra += [(a, tuple(pa)), (cfar, tuple(pa + p["L_far"] * e))]
            eqs += [(a, g["A"]), (cfar, g["B"])]
            wsprings[d].append((eid, a, cfar, k))
            nid += 2
            eid += 1
    wlaws = {}
    if wgroups:
        Ls = sorted({round(g["L"], 6) for g in wgroups})
        for L in Ls:
            wlaws[(1, L)] = weld.spring_table(90.0, wspec["D"], wspec["Xu"], L, p["k_weld_c"], p["weld_post_rise"])
            wlaws[(2, L)] = weld.spring_table(90.0, wspec["D"], wspec["Xu"], L, post_rise=p["weld_post_rise"])
            wlaws[(3, L)] = weld.spring_table(0.0, wspec["D"], wspec["Xu"], L, post_rise=p["weld_post_rise"])
    with open(path, "w") as f:
        f.write(f"** {c['name']}: spring-bolt model, generated by gen_springbolt.py\n")
        json.dump(dict(conn=c, params=p, layout={k: v for k, v in info.items() if k != "slab"}, Rult=Rult, laws={str(k): v for k, v in laws.items()},
                       bolts=[dict(x=b["x"], z=b["z"], A=b["A"], B=b["Bn"]) for b in bolts],
                       welds=[dict(band=g["band"], side=g["side"], z=g["z"], L=g["L"], A=g["A"], B=g["B"],
                                   n_tab=len(g["tab"]), n_sup=len(g["sup"])) for g in wgroups],
                       weld_spec=wspec if wgroups else None),
                  open(os.path.join(os.path.dirname(path), "params.json"), "w"), indent=1)
        fem.write_nodes(f, m, extra)
        fem.write_elems(f, m)
        for e, ref, name in dcoup:
            f.write(f"*ELEMENT, TYPE=DCOUP3D, ELSET=E{name}\n{e},{ref}\n")
        for d, items in springs.items():
            f.write(f"*ELEMENT, TYPE=SPRINGA, ELSET=ESB{d}\n")
            for e, a, b in items:
                f.write(f"{e},{a},{b}\n")
        for d, items in wsprings.items():
            for L in sorted({round(wgroups[k]["L"], 6) for _, _, _, k in items}):
                f.write(f"*ELEMENT, TYPE=SPRINGA, ELSET=EW{d}_{int(round(L * 1000))}\n")
                for e, a, b, k in items:
                    if round(wgroups[k]["L"], 6) == L:
                        f.write(f"{e},{a},{b}\n")
        for k, g in enumerate(wgroups):
            fem.write_nset(f, f"NWT{k}", g["tab"])
            f.write(f"*DISTRIBUTING COUPLING, ELSET=EWT{k}\nNWT{k},1.\n")
            if not column:
                fem.write_nset(f, f"NWS{k}", g["sup"])
                f.write(f"*DISTRIBUTING COUPLING, ELSET=EWS{k}\nNWS{k},1.\n")
        for (d, L), tabl in wlaws.items():
            f.write(f"*SPRING, ELSET=EW{d}_{int(round(L * 1000))}, NONLINEAR\n\n")
            for F, dl in tabl:
                f.write(f"{F:.6e},{dl:.6e}\n")
        for k, b in enumerate(bolts):
            fem.write_nset(f, f"NBT{k}", b["tab"])
            fem.write_nset(f, f"NBW{k}", b["web"])
            f.write(f"*DISTRIBUTING COUPLING, ELSET=EBT{k}\nNBT{k},1.\n")
            f.write(f"*DISTRIBUTING COUPLING, ELSET=EBW{k}\nNBW{k},1.\n")
        for d in (1, 3):
            f.write(f"*SPRING, ELSET=ESB{d}, NONLINEAR\n\n")
            for F, dl in laws[d]:
                f.write(f"{F:.6e},{dl:.6e}\n")
        f.write(f"*SPRING, ELSET=ESB2\n\n{p['k_axial']:.1f}\n")
        if gref:
            f.write("*ELEMENT, TYPE=SPRING1, ELSET=EGTW\n")
            for j, (sgn, r_, rot) in enumerate(gref):
                f.write(f"{eid + j},{rot}\n")
            f.write(f"*SPRING, ELSET=EGTW\n2\n{p['k_twist'] * 1e6:.6e}\n")
        f.write("*EQUATION\n")
        for slave, master in eqs:
            for dof in (1, 2, 3):
                f.write(f"2\n{slave},{dof},1.,{master},{dof},-1.\n")
        if gref:
            for sgn, r_, rot in gref:
                fem.write_nset(f, f"GEND{'P' if sgn > 0 else 'M'}", gends[sgn])
                f.write(f"*RIGID BODY, NSET=GEND{'P' if sgn > 0 else 'M'}, REF NODE={r_}, ROT NODE={rot}\n")
            fem.write_nset(f, "GFIX", [r_ for _, r_, _ in gref])
        else:
            fem.write_nset(f, "GFIX", gfix + wfix)
        fem.write_nset(f, "BEND_X", bend)
        fem.write_nset(f, "BC_PATCH", bC)
        fem.write_nset(f, "REFN", [REF])
        fem.write_nset(f, "REFC", [REFC])
        fem.write_nset(f, "BOLTREF", [b["A"] for b in bolts] + [b["Bn"] for b in bolts])
        if wgroups:
            fem.write_nset(f, "WELDREF", [g["A"] for g in wgroups] + [g["B"] for g in wgroups])
        for name, faces in S.items():
            fem.write_surface(f, name, faces)
        mat = c["mat"]
        for part in (("BEAM", "TAB") if c.get("support") == "column" else ("GIRDER", "BEAM", "TAB")):
            fem.write_material(f, part, 200000.0, 0.3, fem.steel_true_curve(*mat[part.lower()], eps_sh=p["eps_sh"], hard_end=p["hard_end"]))
            f.write(f"*SOLID SECTION, ELSET=E_{part}, MATERIAL={part}\n")
        f.write(f"*RIGID BODY, NSET=BEND_X, REF NODE={REF}, ROT NODE={ROT}\n")
        f.write(f"*RIGID BODY, NSET=BC_PATCH, REF NODE={REFC}, ROT NODE={ROTC}\n")
        if "gweb" in S and not wgroups:
            f.write("*TIE, NAME=WELD, POSITION TOLERANCE=0.05\ntab_weld,gweb\n")
        if "tab_top" in S:
            f.write("*TIE, NAME=WELDF, POSITION TOLERANCE=0.05\ntab_top,gflange_under\n")
        if info["slab"]:
            if gref:
                raise RuntimeError("slab restraint is meant for fixed girder ends (k_twist = 0)")
            e_s = eid + len(gref)
            for key, name in (("top", "SLAB_TOP"), ("bot", "SLAB_BOT")):
                if key not in info["slab"]:
                    continue
                ns = info["slab"][key]
                fem.write_nset(f, name, ns)
                if p["k_slab"] > 0:     # elastic restraint (Goldstein Apt: HSS bars, rods and angles), linear
                    f.write(f"*ELEMENT, TYPE=SPRING1, ELSET=E{name}\n")
                    for j, n in enumerate(ns):
                        f.write(f"{e_s + j},{n}\n")
                    f.write(f"*SPRING, ELSET=E{name}\n1\n{p['k_slab'] / len(ns):.6e}\n")
                    e_s += len(ns)
                else:
                    f.write(f"*BOUNDARY\n{name},1,1\n")
                if key == "top" and p["slab_top"] >= 2:
                    f.write(f"*BOUNDARY\n{name},3,3\n")
        for _, r_, rot in gref:          # end plate: no translation, no rotation about x or z; twist on the spring
            f.write(f"*BOUNDARY\n{rot},1,1\n{rot},3,3\n")
        f.write(f"*BOUNDARY\nGFIX,1,3\n{REF},{2 if p['T_roller'] else 1},2\n{ROT},1,1\n{ROT},3,3\n{REFC},2,2\n{ROTC},1,1\n{ROTC},3,3\n")
        # actuator path: straight to (uC, uT), or piecewise through waypoints reached at equal time intervals
        # (amplitudes in one step: a second *STEP diverged in CalculiX)
        if p["path"]:
            wps = [(0.0, 0.0)] + [tuple(float(v) for v in w.split(",")) for w in p["path"].split(";")]
        elif p["uC2"]:     # C on to uC2 with T held after t = 0.5 (stroke limit of the tension actuator)
            wps = [(0.0, 0.0), (p["uC"], p["uT"]), (p["uC2"], p["uT"])]
        else:
            wps = []
        if wps:
            n = len(wps) - 1
            if p["path"]:   # time proportional to the distance travelled in (uC, uT): even increment sizes
                seg = np.cumsum([0.0] + [math.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(wps, wps[1:])])
                times = seg / seg[-1]
            else:
                times = np.arange(n + 1) / n
            sC = max(abs(w[0]) for w in wps) or 1.0
            sT = max(abs(w[1]) for w in wps) or 1.0
            # CalculiX reads at most 16 entries per line: 4 (time, value) pairs per line
            pairs = lambda vals: "\n".join(",".join(f"{t:.6f},{v:.6f}" for t, v in list(zip(times, vals))[i:i + 4])
                                            for i in range(0, len(vals), 4))
            ampC = pairs([w[0] / sC for w in wps])
            ampT = pairs([w[1] / sT for w in wps])
            f.write(f"*AMPLITUDE, NAME=AMP_C\n{ampC}\n*AMPLITUDE, NAME=AMP_T\n{ampT}\n")
        f.write(f"*STEP, NLGEOM, INC=4000\n*STATIC\n{p['inc0']},1.0,1e-7,{p['incmax']}\n")
        if wps:
            f.write(f"*BOUNDARY, AMPLITUDE=AMP_C\n{REFC},3,3,{sC}\n*BOUNDARY, AMPLITUDE=AMP_T\n{REF},3,3,{sT}\n")
        else:
            f.write(f"*BOUNDARY\n{REF},3,3,{p['uT']}\n{REFC},3,3,{p['uC']}\n")
        f.write("*NODE PRINT, NSET=REFN\nU,RF\n*NODE PRINT, NSET=REFC\nU,RF\n*NODE PRINT, NSET=GFIX, TOTALS=ONLY\nRF\n"
                + ("*NODE PRINT, NSET=GFIX\nRF\n" if c.get("support") == "column" else "") +
                ("*NODE PRINT, NSET=WELDREF\nU\n" if wgroups else "") +
                "*NODE PRINT, NSET=BOLTREF\nU\n*EL PRINT, ELSET=ESB1\nS\n*EL PRINT, ELSET=ESB3\nS\n"
                f"*NODE FILE, FREQUENCYF={p['frq']}\nU\n*EL FILE\nS,E,PEEQ\n*END STEP\n")

    return len(m.ids), sum(len(v[0]) for v in m.elems.values()), Rult


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--conn", help="connection / specimen JSON (data/connections, data/specimens)")
    ap.add_argument("--like", help="re-run a finished model: take the connection and every parameter from "
                                   "models/<run>/params.json, then apply --set")
    ap.add_argument("--set", action="append", default=[])
    a = ap.parse_args()
    if (a.conn is None) == (a.like is None):
        ap.error("give exactly one of --conn and --like")
    if a.like:
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        stored = json.load(open(os.path.join(root, "models", a.like, "params.json")))
        conn = stored["conn"]
        for k, v in stored["params"].items():
            if k in P:
                P[k] = v
    else:
        conn = json.load(open(a.conn))
    for kv in a.set:
        k, v = kv.split("=")
        if k not in P:
            raise SystemExit(f"unknown parameter {k}")
        P[k] = type(P[k])(v)
    if P["slab"]:
        P["slab_top"], P["slab_bot"] = (1, 1) if P["slab"] == 1 else (2, 1)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    nn, ne, Rult = write(a.out, conn, P)
    print(f"{a.out}: {nn} nodes, {ne} C3D10 elements, bolt Rult = {Rult / 1e3:.1f} kN")
