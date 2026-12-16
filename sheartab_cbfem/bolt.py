"""Bolt spring law (component-based FE): one bolt in single shear between a plate and a beam web.

The in-plane law of a bolt spring, as a function of the relative displacement of the two plies:
  * friction: a stiff linear branch up to the slip force mu * T_snug, reached at d_slip, then held;
  * hole clearance: no bearing until the relative displacement exceeds the gap (which may differ for the
    two directions, e.g. 0 downwards for a bolt that starts in bearing under the beam's own weight);
  * bearing: the Crawford-Kulak (1971) curve R = R_ult (1 - exp(-mu_ck * delta))^lambda, with
    mu_ck = 10 /in and lambda = 0.55, the bolt load-deformation law behind the instantaneous-centre method
    of CSA S16 / CISC and AISC.
Fracture is taken at a total deformation of 0.34 in (8.6 mm), checked in post-processing.

Units: N, mm.
"""
import math

import numpy as np

MU_CK = 10.0 / 25.4                   # Crawford-Kulak coefficient (1/mm)
LAMBDA = 0.55                         # Crawford-Kulak exponent
FRACTURE_DEFORMATION = 0.34 * 25.4    # total bolt deformation at fracture (mm)


def ultimate_shear(d, Fu, threads_in_shear_plane=True):
    """Nominal ultimate shear of one bolt in single shear (N): 0.60 Fu Ab, times 0.70 with threads in the
    shear plane. d: bolt diameter (mm), Fu: bolt tensile strength (MPa)."""
    Ab = math.pi / 4 * d ** 2
    return 0.6 * Fu * Ab * (0.7 if threads_in_shear_plane else 1.0)


def crawford_kulak(delta, R_ult, mu_ck=MU_CK, lam=LAMBDA):
    """Bearing force (N) at bearing deformation delta (mm, >= 0)."""
    return R_ult * (1.0 - math.exp(-mu_ck * delta)) ** lam


def force(d, R_ult, gap_neg, gap_pos, mu=0.30, T_snug=10.6e3, d_slip=0.1, mu_ck=MU_CK, lam=LAMBDA):
    """Spring force (N) at relative displacement d (mm, signed): friction + clearance + bearing."""
    Fs, ks = mu * T_snug, mu * T_snug / d_slip
    a, g = abs(d), (gap_pos if d > 0 else gap_neg)
    f = min(ks * a, Fs)
    if a > g:
        f += crawford_kulak(a - g, R_ult, mu_ck, lam)
    return math.copysign(f, d)


def spring_table(R_ult, gap_neg, gap_pos, mu=0.30, T_snug=10.6e3, d_slip=0.1, mu_ck=MU_CK, lam=LAMBDA,
                 d_max=FRACTURE_DEFORMATION):
    """[(force, elongation)] table of the law for a CalculiX *SPRING, NONLINEAR definition, over negative and
    positive elongation, refined near slip and the start of bearing and run to 3 d_max beyond each gap. The
    table is extended with a small positive slope at both ends (CalculiX extrapolates with constant force)."""
    def F(d):
        return force(d, R_ult, gap_neg, gap_pos, mu, T_snug, d_slip, mu_ck, lam)

    pts = {0.0}
    for g in (gap_neg, gap_pos):
        for d in (0.02, 0.05, d_slip, 0.2):
            pts.update({d, d + g})
        for d in np.geomspace(0.01, 3 * d_max, 30):
            pts.add(g + d)
    pos = sorted(x for x in pts if x > 0)
    neg = sorted(-x for x in pts if x > 0)
    tab = [(F(d), d) for d in neg + [0.0] + pos]
    big = 200.0
    return [(tab[0][0] - 1.0 * big, -big)] + tab + [(tab[-1][0] + 1.0 * big, big)]
