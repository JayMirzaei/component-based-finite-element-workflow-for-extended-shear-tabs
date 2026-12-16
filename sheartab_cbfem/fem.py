"""Shared helpers: gmsh mesh -> CalculiX input deck (C3D10 solids, facial surfaces, materials).

Units throughout: N, mm, MPa.

Each part is a gmsh volume (or several) meshed independently: parts that touch do not
share nodes, they interact through contact pairs. A named surface is a list of geometric
surfaces of one part; it is written as a CalculiX element-face surface.
"""
import numpy as np
import gmsh

# gmsh 10-node tet: mid nodes on edges (0,1),(1,2),(0,2),(0,3),(2,3),(1,3)
# CalculiX/Abaqus C3D10: mid nodes 5..10 on edges (1,2),(2,3),(3,1),(1,4),(2,4),(3,4)
GMSH_TO_CCX_TET10 = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
# C3D10 faces (corner nodes, 0-based) in CalculiX face numbering S1..S4
TET_FACES = {1: (0, 1, 2), 2: (0, 3, 1), 3: (1, 3, 2), 4: (2, 3, 0)}


class Mesh:
    """Collects the meshed parts after gmsh.model.mesh.generate(3)."""

    def __init__(self):
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        xyz = xyz.reshape(-1, 3)
        self.tag2id = {}
        self.ids, self.xyz = [], []
        # compact numbering: only nodes that belong to 3D elements are kept (done lazily below)
        self._all = dict(zip(tags.tolist(), xyz))
        self.elems = {}          # part -> (elem ids array, conn array (n,10) of node ids)
        self.faces = {}          # part -> {sorted corner triple: (elem id, face no)}
        self.next_elem = 1

    def node_id(self, tag):
        nid = self.tag2id.get(tag)
        if nid is None:
            nid = len(self.ids) + 1
            self.tag2id[tag] = nid
            self.ids.append(nid)
            self.xyz.append(self._all[tag])
        return nid

    def add_part(self, name, vol_tags):
        eids, conns = [], []
        for v in vol_tags:
            etypes, etags, enodes = gmsh.model.mesh.getElements(3, v)
            for et, en in zip(etypes, enodes):
                if et != 11:
                    raise RuntimeError(f"part {name}: element type {et} is not a 10-node tet")
                for row in en.reshape(-1, 10):
                    conn = [self.node_id(int(row[i])) for i in GMSH_TO_CCX_TET10]
                    conns.append(conn)
        conns = np.array(conns, dtype=np.int64)
        X = np.array(self.xyz)
        # positive volume: (x2-x1) x (x3-x1) . (x4-x1) > 0
        p = X[conns[:, :4] - 1]
        vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
        neg = vol < 0
        if neg.any():          # swap corners 2,3 and the matching mid nodes
            c = conns[neg]
            conns[neg] = c[:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
        # mid-node check (catches a wrong node-order mapping); mid nodes on curved
        # boundaries sit on the geometry, so: median offset ~0, max offset << edge length
        X = np.array(self.xyz)
        for (a, b), m in zip([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)], range(4, 10)):
            L = np.linalg.norm(X[conns[:, a] - 1] - X[conns[:, b] - 1], axis=1)
            err = np.linalg.norm(X[conns[:, m] - 1] - 0.5 * (X[conns[:, a] - 1] + X[conns[:, b] - 1]), axis=1)
            if np.median(err / L) > 1e-6 or (err / L).max() > 0.25:
                raise RuntimeError(f"part {name}: mid node {m} off edge midpoint (max {(err / L).max():.3f} L)")
        n = len(conns)
        eids = np.arange(self.next_elem, self.next_elem + n)
        self.next_elem += n
        self.elems[name] = (eids, conns)
        fmap = {}
        for e, c in zip(eids, conns):
            for fno, (i, j, k) in TET_FACES.items():
                fmap.setdefault(tuple(sorted((c[i], c[j], c[k]))), []).append((int(e), fno))
        self.faces[name] = fmap

    def surface(self, part, surf_tags):
        """Element faces of `part` lying on the given geometric surfaces
        (both sides for an internal surface)."""
        out = []
        fmap = self.faces[part]
        for s in surf_tags:
            etypes, etags, enodes = gmsh.model.mesh.getElements(2, s)
            for et, en in zip(etypes, enodes):
                npe = {9: 6, 2: 3}[et]
                for row in en.reshape(-1, npe):
                    key = tuple(sorted(self.tag2id[int(t)] for t in row[:3]))
                    if key not in fmap:
                        raise RuntimeError(f"surface {s} face not found in part {part}")
                    out.extend(fmap[key])
        return out

    def nodes_of(self, part):
        return np.unique(self.elems[part][1])

    def coords(self):
        return np.array(self.xyz)


def surfaces_of(vol_tags):
    """Geometric boundary surfaces of volumes with their centre of mass and bounding box."""
    out = []
    for v in vol_tags:
        for dim, s in gmsh.model.getBoundary([(3, v)], oriented=False):
            com = np.array(gmsh.model.occ.getCenterOfMass(2, s))
            bb = np.array(gmsh.model.getBoundingBox(2, s))
            out.append((s, com, bb))
    return out


def pick(surfs, cond):
    return sorted({s for s, com, bb in surfs if cond(com, bb)})


def steel_true_curve(Fy, Fu, E=200000.0, eps_sh=0.015, eps_u=0.15, hard_end=0.10, n_pts=12):
    """Plastic table (true stress, plastic strain) from an engineering curve:
    elastic to Fy, plateau to eps_sh, hardening to Fu at eps_u (eng.), then a mild linear
    extension (hard_end * Fu over unit true strain) so the table never runs out."""
    pts = [(Fy, 0.0)]
    eng = [(Fy, eps_sh)] if eps_sh > 0 else []
    for k in range(1, n_pts + 1):
        x = k / n_pts
        e = eps_sh + (eps_u - eps_sh) * x
        s = Fy + (Fu - Fy) * (1 - (1 - x) ** 2.5)
        eng.append((s, e))
    for s, e in eng:
        st, et = s * (1 + e), np.log(1 + e)
        ep = et - st / E
        if ep > pts[-1][1] + 1e-6:
            pts.append((st, ep))
    st, ep = pts[-1]
    pts.append((st + hard_end * Fu * (1.0 - ep), 1.0))
    return pts


def write_nodes(f, mesh, extra=()):
    f.write("*NODE, NSET=NALL\n")
    for i, (x, y, z) in zip(mesh.ids, mesh.xyz):
        f.write(f"{i},{x:.6f},{y:.6f},{z:.6f}\n")
    for i, (x, y, z) in extra:
        f.write(f"{i},{x:.6f},{y:.6f},{z:.6f}\n")


def write_elems(f, mesh):
    for part, (eids, conns) in mesh.elems.items():
        f.write(f"*ELEMENT, TYPE=C3D10, ELSET=E_{part}\n")
        for e, c in zip(eids, conns):
            f.write(f"{e}," + ",".join(str(int(n)) for n in c) + "\n")


def write_nset(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    ids = list(map(int, ids))
    for k in range(0, len(ids), 12):
        f.write(",".join(map(str, ids[k:k + 12])) + ",\n")


def write_surface(f, name, faces):
    f.write(f"*SURFACE, NAME={name}, TYPE=ELEMENT\n")
    for e, fno in faces:
        f.write(f"{e},S{fno}\n")


def write_material(f, name, E, nu, plastic=None, expansion=None):
    f.write(f"*MATERIAL, NAME={name}\n*ELASTIC\n{E},{nu}\n")
    if plastic:
        f.write("*PLASTIC\n")
        for s, ep in plastic:
            f.write(f"{s:.3f},{ep:.6f}\n")
    if expansion is not None:
        f.write("*EXPANSION, TYPE=ORTHO\n" + ",".join(f"{a:g}" for a in expansion) + "\n")
