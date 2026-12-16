"""Beam-to-girder unstiffened extended shear tab: gmsh geometry -> CalculiX deck.

Axes: y = girder axis, x = beam axis (beam frames in from +x), z = up; top of girder steel at z = 0.
Girder web centred on x = 0. The tab is welded (tied) to the girder web face x = twg/2 along its
full depth (1-sided weld = web only), occupies y in [0, tp]; the beam web lies against it at
y in [tp, tp + twb]. Bolts run along +y (head on the tab side, nut on the beam side).

Parts and interactions
  GIRDER, TAB, BEAM (solids, C3D10), bolts: SHANK (pretension shrinkage) + BEND (head, nut)
  tab edge -- girder web : *TIE (weld, rigid)
  beam web -- tab        : frictional contact (faying surface)
  shank -- holes, head -- tab, nut -- beam web : frictionless contact
Loading
  step 1: bolt pretension (thermal shrinkage of shanks), beam end held
  step 2: McGill test arrangement: compression actuator at x_C (rigid block over the beam section,
          on rollers: x and rotation free) pushed down by uC; tension actuator at the beam end x_T
          (pinned) moved up by uT. Connection shear V = C - T; the uT/uC ratio sets the V-theta path.
Girder segment ends fixed.

    .venv/bin/python src/gen_sheartab.py models/c6/c6.inp --conn data/specimens/hertz_c6.json [--set k=v]
"""
import argparse
import json
import os
import sys

import gmsh
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import fem  # noqa: E402

# numerical / modelling parameters (connection geometry comes from the --conn file)
P = dict(
    Lg_half=525.0,          # girder segment half length (y); ends fixed (McGill stub columns ~1050 apart)
    x_C=500.0,              # compression actuator (down, on rollers: rotation and x free), from girder web
    x_T=3500.0,             # tension actuator at the beam end (up, pinned)
    patch=50.0,             # half length of the rigid loading block at C (plate + stiffeners)
    uC=-10.0, uT=10.0,      # imposed vertical displacements at C and T (mm); ratio sets the V-theta path
    h_fine=4.0, h_mid=10.0, h_far=25.0,
    mu=0.30, K=1.0e5, stick=1.0e3,
    k_weak=50.0,                   # stabilising springs on each bolt head (N/mm)
    dT=-420.0, alpha=1.0e-5,
    head_h=12.0, nut_h=16.0,
    bearing=1,              # 1: bolts start in bearing (on the bottom of the tab hole, top of the web hole)
    frq=2,                  # write results every frq-th increment
    inc0=0.1, incmax=0.1, inc2=0.005, incmax2=0.02,
)


def wsection(occ, x0, x1, y_c, z_top, d, bf, tf, tw, axis):
    """W section solid (no fillets). axis 'x': member along x, web in the xz plane centred on y = y_c.
    axis 'y': member along y (x0, x1 are y limits), web centred on x = y_c."""
    if axis == "x":
        tf_ = occ.addBox(x0, y_c - bf / 2, z_top - tf, x1 - x0, bf, tf)
        bf_ = occ.addBox(x0, y_c - bf / 2, z_top - d, x1 - x0, bf, tf)
        w = occ.addBox(x0, y_c - tw / 2, z_top - d + tf, x1 - x0, tw, d - 2 * tf)
    else:
        tf_ = occ.addBox(y_c - bf / 2, x0, z_top - tf, bf, x1 - x0, tf)
        bf_ = occ.addBox(y_c - bf / 2, x0, z_top - d, bf, x1 - x0, tf)
        w = occ.addBox(y_c - tw / 2, x0, z_top - d + tf, tw, x1 - x0, d - 2 * tf)
    out, _ = occ.fuse([(3, tf_)], [(3, bf_), (3, w)])
    return out


def layout(c):
    """Bolt and tab coordinates from the connection description."""
    G, B = c.get("girder"), c["beam"]
    column = c.get("support") == "column"
    xw = 0.0 if column else G["tw"] / 2                # weld line (column flange face / girder web face)
    xs = [xw + c["x_col1"] + k * c["sh"] for k in range(c["n_cols"])]
    z_b1 = -c["z_b1"]                                  # first (top) bolt row
    zs = [z_b1 - k * c["sv"] for k in range(c["n_rows"])]
    tab = dict(x0=xw, x1=xs[-1] + c["he"], z1=z_b1 + c.get("ve_top", c["ve"]), z0=zs[-1] - c["ve"])
    x_beam = c["x_beam_end"] if column else G["bf"] / 2 + c["gap"]   # beam end (clears the girder flange tips)
    return xs, zs, tab, x_beam


def build(c, p):
    G, B = c["girder"], c["beam"]
    tp, twb = c["tp"], B["tw"]
    xs, zs, tab, x_beam = layout(c)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("sheartab")
    occ = gmsh.model.occ
    # girder (along y), centred on x = 0
    girder = wsection(occ, -p["Lg_half"], p["Lg_half"], 0.0, 0.0, G["d"], G["bf"], G["tf"], G["tw"], "y")
    # tab
    T = occ.addBox(tab["x0"], 0, tab["z0"], tab["x1"] - tab["x0"], tp, tab["z1"] - tab["z0"])
    # beam: web centre at y = tp + twb/2, top at z = -offset
    beam = wsection(occ, x_beam, p["x_T"], tp + twb / 2, -c.get("beam_offset", 0.0),
                    B["d"], B["bf"], B["tf"], B["tw"], "x")
    holes_t, holes_b = [], []
    # bolts in bearing under gravity shear: tab hole centred above the bolt, web hole below it
    cl = (c["hole"] - c["d"]) / 2 * (1 - 1e-3) if p["bearing"] else 0.0
    for x in xs:
        for z in zs:
            holes_t.append((3, occ.addCylinder(x, -1, z + cl, 0, tp + 2, 0, c["hole"] / 2)))
            holes_b.append((3, occ.addCylinder(x, tp - 1, z - cl, 0, twb + 2, 0, c["hole"] / 2)))
    T = occ.cut([(3, T)], holes_t)[0][0][1]
    beam = occ.cut(beam, holes_b)[0]
    girder_v = [t for _, t in girder]
    beam_v = [t for _, t in beam]
    # bolts: head (y < 0), shank cut at the shear plane y = tp, nut (y > tp + twb)
    shanks, ends = [], []
    for x in xs:
        for z in zs:
            h = occ.addCylinder(x, -p["head_h"], z, 0, p["head_h"], 0, c["head_d"] / 2)
            s1 = occ.addCylinder(x, 0, z, 0, tp, 0, c["d"] / 2)
            s2 = occ.addCylinder(x, tp, z, 0, twb, 0, c["d"] / 2)
            n = occ.addCylinder(x, tp + twb, z, 0, p["nut_h"], 0, c["head_d"] / 2)
            frag, _ = occ.fragment([(3, h), (3, s1)], [(3, s2), (3, n)])
            occ.synchronize()
            for _, v in frag:
                yc = occ.getCenterOfMass(3, v)[1]
                (shanks if 0 < yc < tp + twb else ends).append(v)
    occ.synchronize()

    # mesh size: fine around the bolt group and the tab, graded outwards
    f = gmsh.model.mesh.field
    box = f.add("Box")
    f.setNumber(box, "VIn", p["h_fine"])
    f.setNumber(box, "VOut", p["h_far"])
    f.setNumber(box, "XMin", -G["tw"] / 2 - 5)
    f.setNumber(box, "XMax", tab["x1"] + 30)
    f.setNumber(box, "YMin", -p["head_h"] - 5)
    f.setNumber(box, "YMax", tp + twb + p["nut_h"] + 5)
    f.setNumber(box, "ZMin", tab["z0"] - 30)
    f.setNumber(box, "ZMax", tab["z1"] + 30)
    f.setNumber(box, "Thickness", 150)
    f.setAsBackgroundMesh(box)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.model.mesh.generate(3)

    m = fem.Mesh()
    m.add_part("GIRDER", girder_v)
    m.add_part("TAB", [T])
    m.add_part("BEAM", beam_v)
    m.add_part("SHANK", shanks)
    m.add_part("BEND", ends)

    tol = 1e-3
    sG, sT, sB = fem.surfaces_of(girder_v), fem.surfaces_of([T]), fem.surfaces_of(beam_v)
    sS, sE = fem.surfaces_of(shanks), fem.surfaces_of(ends)
    r_h, r_b = c["hole"] / 2, c["d"] / 2
    is_cyl = lambda r: (lambda cm, bb: abs((bb[3] - bb[0]) / 2 - r) < 1e-2 and abs((bb[5] - bb[2]) / 2 - r) < 1e-2
                        and (bb[4] - bb[1]) > 1.0)
    plane_y = lambda y: (lambda cm, bb: abs(bb[1] - y) < tol and abs(bb[4] - y) < tol)
    S = {}
    S["holeT"] = m.surface("TAB", fem.pick(sT, is_cyl(r_h)))
    S["holeB"] = m.surface("BEAM", fem.pick(sB, is_cyl(r_h)))
    S["shT"] = m.surface("SHANK", fem.pick(sS, lambda cm, bb: is_cyl(r_b)(cm, bb) and bb[4] < tp + tol))
    S["shB"] = m.surface("SHANK", fem.pick(sS, lambda cm, bb: is_cyl(r_b)(cm, bb) and bb[1] > tp - tol))
    S["tab_y0"] = m.surface("TAB", fem.pick(sT, plane_y(0.0)))
    S["tab_ytp"] = m.surface("TAB", fem.pick(sT, plane_y(tp)))
    S["web_ytp"] = m.surface("BEAM", fem.pick(sB, plane_y(tp)))
    S["web_out"] = m.surface("BEAM", fem.pick(sB, plane_y(tp + twb)))
    big = lambda cm, bb: (bb[3] - bb[0]) > c["d"] + 1
    S["head"] = m.surface("BEND", fem.pick(sE, lambda cm, bb: plane_y(0.0)(cm, bb) and big(cm, bb)))
    S["nut"] = m.surface("BEND", fem.pick(sE, lambda cm, bb: plane_y(tp + twb)(cm, bb) and big(cm, bb)))
    S["tab_weld"] = m.surface("TAB", fem.pick(sT, lambda cm, bb: abs(bb[0] - tab["x0"]) < tol and abs(bb[3] - tab["x0"]) < tol))
    S["gweb"] = m.surface("GIRDER", fem.pick(sG, lambda cm, bb: abs(bb[0] - G["tw"] / 2) < tol and abs(bb[3] - G["tw"] / 2) < tol))
    # shear planes (y = tp) of each bolt: faces of shank elements on the tab side
    X = m.coords()
    eS, cS = m.elems["SHANK"]
    yc = X[cS[:, :4] - 1, 1].mean(axis=1)
    tabside = set(eS[yc < tp].tolist())
    discs = fem.pick(sS, lambda cm, bb: plane_y(tp)(cm, bb) and (bb[3] - bb[0]) < c["d"] + 0.1)
    S["shear_planes"] = [(e, k) for e, k in m.surface("SHANK", discs) if e in tabside]
    for k, v in S.items():
        if not v:
            raise RuntimeError(f"surface {k} is empty")
    gn = m.nodes_of("GIRDER")
    gfix = [i for i in gn if abs(abs(X[i - 1, 1]) - p["Lg_half"]) < tol]
    bn = m.nodes_of("BEAM")
    bend = [i for i in bn if abs(X[i - 1, 0] - p["x_T"]) < tol]
    bC = [i for i in bn if abs(X[i - 1, 0] - p["x_C"]) <= p["patch"] + tol]
    en = m.nodes_of("BEND")
    gmsh.finalize()
    info = dict(xs=xs, zs=zs, tab=tab, x_beam=x_beam)
    info["bC"] = bC
    return m, S, gfix, bend, en, info


def write(path, c, p):
    m, S, gfix, bend, en, info = build(c, p)
    X = m.coords()
    nn = len(m.ids)
    B = c["beam"]
    z_mid = -c.get("beam_offset", 0.0) - B["d"] / 2
    REF, ROT, REFC, ROTC = nn + 1, nn + 2, nn + 3, nn + 4
    yw = c["tp"] + B["tw"] / 2
    extra = [(REF, (p["x_T"], yw, z_mid)), (ROT, (0.0, 0.0, 0.0)),
             (REFC, (p["x_C"], yw, -c.get("beam_offset", 0.0))), (ROTC, (0.0, 0.0, 0.0))]
    bC = info.pop("bC")
    # weak springs on each bolt head (x, y, z at the centre; z at the rim against spin)
    springs, k = [], nn + 5
    for x in info["xs"]:
        for z in info["zs"]:
            def near(pt):
                return int(en[np.argmin(np.linalg.norm(X[en - 1] - pt, axis=1))])
            c0 = near((x, -p["head_h"], z))
            c1 = near((x + c["head_d"] / 2, -p["head_h"], z))
            for node, off in ((c0, (-100, 0, 0)), (c0, (0, -100, 0)), (c0, (0, 0, -100)), (c1, (0, 0, -100))):
                extra.append((k, tuple(X[node - 1] + np.array(off))))
                springs.append((node, k))
                k += 1
    with open(path, "w") as f:
        f.write(f"** {c['name']}: beam-to-girder extended shear tab, generated by gen_sheartab.py\n")
        json.dump(dict(conn=c, params=p, layout=info), open(os.path.join(os.path.dirname(path), "params.json"), "w"), indent=1)
        fem.write_nodes(f, m, extra)
        fem.write_elems(f, m)
        nel = m.next_elem
        f.write("*ELEMENT, TYPE=SPRINGA, ELSET=E_WEAK\n")
        for j, (a, b) in enumerate(springs):
            f.write(f"{nel + j},{a},{b}\n")
        f.write(f"*SPRING, ELSET=E_WEAK\n\n{p['k_weak']:.1f}\n")
        fem.write_nset(f, "GFIX", gfix)
        fem.write_nset(f, "BEND_X", bend)
        fem.write_nset(f, "GROUND", [b for _, b in springs])
        fem.write_nset(f, "SHANKN", m.nodes_of("SHANK"))
        fem.write_nset(f, "REFN", [REF])
        fem.write_nset(f, "REFC", [REFC])
        fem.write_nset(f, "BC_PATCH", bC)
        for name, faces in S.items():
            fem.write_surface(f, name, faces)
        mat = c["mat"]
        fem.write_material(f, "GIRDER", 200000.0, 0.3, fem.steel_true_curve(*mat["girder"]))
        fem.write_material(f, "BEAM", 200000.0, 0.3, fem.steel_true_curve(*mat["beam"]))
        fem.write_material(f, "TAB", 200000.0, 0.3, fem.steel_true_curve(*mat["tab"]))
        bolt = fem.steel_true_curve(*mat["bolt"], eps_sh=0.0, eps_u=0.10)
        fem.write_material(f, "SHANK", 200000.0, 0.3, bolt, expansion=(0.0, p["alpha"], 0.0))
        fem.write_material(f, "BEND", 200000.0, 0.3, bolt)
        for part in ("GIRDER", "TAB", "BEAM", "SHANK", "BEND"):
            f.write(f"*SOLID SECTION, ELSET=E_{part}, MATERIAL={part}\n")
        f.write(f"*RIGID BODY, NSET=BEND_X, REF NODE={REF}, ROT NODE={ROT}\n")
        f.write(f"*RIGID BODY, NSET=BC_PATCH, REF NODE={REFC}, ROT NODE={ROTC}\n")
        f.write("*TIE, NAME=WELD, POSITION TOLERANCE=0.05\ntab_weld,gweb\n")
        if p["mu"] > 0:
            f.write(f"*SURFACE INTERACTION, NAME=STEEL\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n{p['K']:g}\n"
                    f"*FRICTION\n{p['mu']},{p['stick']:g}\n")
        f.write(f"*SURFACE INTERACTION, NAME=SMOOTH\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n{p['K']:g}\n")
        # faying surface: friction (mu > 0) or frictionless (mu = 0; snug-tight bolts clamp very little)
        f.write(f"*CONTACT PAIR, INTERACTION={'STEEL' if p['mu'] > 0 else 'SMOOTH'}, TYPE=SURFACE TO SURFACE\nweb_ytp,tab_ytp\n")
        f.write("*CONTACT PAIR, INTERACTION=SMOOTH, TYPE=SURFACE TO SURFACE\nshT,holeT\nshB,holeB\nhead,tab_y0\nnut,web_out\n")
        f.write("*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL,0.0\n")
        # lateral bracing: no out-of-plane translation or twist at the actuators; C on rollers (x free)
        f.write(f"*BOUNDARY\nGFIX,1,3\nGROUND,1,3\n{REF},1,2\n{ROT},1,1\n{ROT},3,3\n"
                f"{REFC},2,2\n{ROTC},1,1\n{ROTC},3,3\n")
        out = ("*NODE PRINT, NSET=REFN\nU,RF\n*NODE PRINT, NSET=REFC\nU,RF\n*NODE PRINT, NSET=GFIX, TOTALS=ONLY\nRF\n"
               "*SECTION PRINT, SURFACE=shear_planes, NAME=SP1\nSOF,SOM\n"
               f"*NODE FILE, FREQUENCYF={p['frq']}\nU\n*EL FILE\nS,PEEQ\n*CONTACT FILE\nCDIS,CSTR\n")
        f.write(f"*STEP, NLGEOM, INC=200\n*STATIC\n{p['inc0']},1.0,1e-6,{p['incmax']}\n")
        f.write(f"*BOUNDARY\n{REF},3,3,0.0\n{REFC},3,3,0.0\n"
                f"*TEMPERATURE\nNALL,0.0\nSHANKN,{p['dT']}\n" + out + "*END STEP\n")
        f.write(f"*STEP, NLGEOM, INC=2000\n*STATIC\n{p['inc2']},1.0,1e-7,{p['incmax2']}\n")
        f.write(f"*BOUNDARY\n{REF},3,3,{p['uT']}\n{REFC},3,3,{p['uC']}\n" + out + "*END STEP\n")
    return len(m.ids), sum(len(v[0]) for v in m.elems.values())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--conn", required=True)
    ap.add_argument("--set", action="append", default=[])
    a = ap.parse_args()
    conn = json.load(open(a.conn))
    for kv in a.set:
        k, v = kv.split("=")
        P[k] = type(P[k])(v)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    nn, ne = write(a.out, conn, P)
    print(f"{a.out}: {nn} nodes, {ne} C3D10 elements")
