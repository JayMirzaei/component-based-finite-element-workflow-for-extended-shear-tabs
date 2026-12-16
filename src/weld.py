"""Fillet weld as springs (component-based FE): load-deformation law and weld-line discretization.

The tab-to-support fillet welds are split into bands along the weld (z) and into two sides (one fillet on
each face of the tab). For each band and side, the tab nodes under the weld leg are tied by a distributing
coupling to a reference node; on the support side another reference node is coupled to the girder web nodes
under the other leg (or is fixed for a rigid column flange). Three SPRINGA springs between the two reference
nodes carry the weld force:
  * z (along the weld, longitudinal, theta = 0) and y (across the weld, transverse, theta = 90 deg):
    the fillet weld law of AISC 360-22 Section J2.4 (Lesik and Kennedy 1990), which is also the basis of
    the instantaneous-centre weld tables used with CSA S16:
        R = 0.60 Xu (0.707 D L) (1 + 0.5 sin^1.5 theta) [p (1.9 - 0.9 p)]^0.3,   p = delta / delta_m
        delta_m = 0.209 (theta + 2)^-0.32 D,   delta_u = min(1.087 (theta + 6)^-0.65 D, 0.17 D)
    with nominal strength (no resistance factor). Beyond delta_u the force is held (fracture is detected
    in post-processing from the deformation, as for the bolts).
  * x (normal to the support face): tension follows the transverse law; compression is bearing of the tab
    end on the support (stiff linear).
The three directions are uncoupled; post-processing checks fracture with the resultant deformation and its
angle to the weld axis.
"""
import math

import numpy as np


def law_constants(theta_deg, D):
    dm = 0.209 * (theta_deg + 2.0) ** -0.32 * D
    du = min(1.087 * (theta_deg + 6.0) ** -0.65 * D, 0.17 * D)
    return dm, du


def strength(theta_deg, D, Xu, L):
    """Nominal fillet weld resistance (N) for leg D (mm), electrode strength Xu (MPa), length L (mm)."""
    return 0.60 * Xu * 0.707 * D * L * (1.0 + 0.5 * math.sin(math.radians(theta_deg)) ** 1.5)


def curve(theta_deg, D, Xu, L, n=24, post_rise=0.001):
    """[(force, deformation)] for deformation >= 0, monotonic, held beyond delta_u (the force rises by the
    fraction post_rise from delta_u to 100 delta_u: a small positive tangent for the solver)."""
    dm, du = law_constants(theta_deg, D)
    Rn = strength(theta_deg, D, Xu, L)
    pts, fmax = [(0.0, 0.0)], 0.0
    for d in np.geomspace(0.01 * dm, du, n):
        p = d / dm
        fmax = max(fmax, Rn * (p * (1.9 - 0.9 * p)) ** 0.3)      # keep the table monotonic (no softening)
        pts.append((fmax, float(d)))
    pts.append((fmax * (1.0 + post_rise), 100.0 * du))                        # small slope: CalculiX extrapolates flat
    return pts


def spring_table(theta_deg, D, Xu, L, compression_stiffness=None, post_rise=0.001):
    """Spring table over negative and positive elongation. If compression_stiffness is given, positive
    elongation (support moving away from the tab end = compression of the joint) is a stiff linear spring
    and negative elongation is weld tension; otherwise the law is symmetric."""
    c = curve(theta_deg, D, Xu, L, post_rise=post_rise)
    neg = [(-f, -d) for f, d in reversed(c[1:])]
    if compression_stiffness:
        big = c[-1][1]
        pos = [(compression_stiffness * big, big)]
    else:
        pos = c[1:]
    return neg + [(0.0, 0.0)] + pos


def bands(z_nodes_tab, z_nodes_sup, z0, z1, band, min_nodes=3):
    """Split [z0, z1] into equal bands of about `band` mm such that every band has at least min_nodes tab
    nodes and support nodes on each side. z_nodes_*: dict side -> array of node z. Returns the band edges."""
    depth = z1 - z0
    n = max(1, int(round(depth / band)))
    while n >= 1:
        edges = np.linspace(z0, z1, n + 1)
        ok = True
        for zs in list(z_nodes_tab.values()) + list(z_nodes_sup.values()):
            k = np.clip(np.searchsorted(edges, zs, side="right") - 1, 0, n - 1)
            if np.bincount(k, minlength=n).min() < min_nodes:
                ok = False
                break
        if ok:
            return edges
        n -= 1
    raise RuntimeError("weld: too few nodes along the weld line for any band split")


def band_index(edges, z):
    return int(np.clip(np.searchsorted(edges, z, side="right") - 1, 0, len(edges) - 2))
