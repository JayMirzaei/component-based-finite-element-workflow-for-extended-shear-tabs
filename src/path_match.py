"""Actuator path that makes the FE follow a measured shear-rotation curve (open-loop inverse).

The McGill tests were run along a target shear-rotation path. In the FE the two actuators are displacement
controlled, so V and theta_conn are both responses. From two earlier runs A and B of the same model that used
different actuator directions, the local sensitivity of (V, theta) to the actuator displacements (uC, uT) is
estimated at each shear level:
    [dV/dt, dtheta/dt]_A,B = J(V) [duC/dt, duT/dt]_A,B    ->    J(V) = Y U^-1
and the measured curve is followed segment by segment: du = J(V)^-1 [dV, dtheta]. The resulting waypoints are
written as a `path` string for gen_springbolt.py. The path is extended beyond the end of the target in the last
direction, so the FE can show what happens past the test peak.

    .venv/bin/python src/path_match.py models/c1_w/c1_w models/c1_wp/c1_wp data/tests/hertz_c1_vtheta.csv \
        --upto 0.017 --extend 0.030
"""
import argparse
import json
import math
import os
import sys

import numpy as np


def actuator_history(params, times):
    """(uC, uT) at the given step times, from the stored generator parameters."""
    p = params["params"]
    if p.get("path"):
        wps = [(0.0, 0.0)] + [tuple(float(v) for v in w.split(",")) for w in p["path"].split(";")]
        seg = np.cumsum([0.0] + [math.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(wps, wps[1:])])
        tw = seg / seg[-1]
    elif p.get("uC2"):
        wps = [(0.0, 0.0), (p["uC"], p["uT"]), (p["uC2"], p["uT"])]
        tw = np.array([0.0, 0.5, 1.0])
    else:
        wps, tw = [(0.0, 0.0), (p["uC"], p["uT"])], np.array([0.0, 1.0])
    w = np.array(wps)
    return np.column_stack([np.interp(times, tw, w[:, 0]), np.interp(times, tw, w[:, 1])])


def rates(run, nlev=60):
    """Per shear level: rates d(V, theta)/dt and d(uC, uT)/dt, from the monotonic rising part of the run."""
    d = np.genfromtxt(run + "_vtheta.csv", delimiter=",", names=True)
    prm = json.load(open(os.path.join(os.path.dirname(run), "params.json")))
    t, V, th = d["time"], d["V_kN"], d["theta_conn"]
    k = int(np.argmax(V))
    t, V, th = t[: k + 1], V[: k + 1], th[: k + 1]
    u = actuator_history(prm, t)
    levels = np.linspace(V[1], 0.97 * V[-1], nlev)
    out = []
    for lv in levels:
        i = int(np.clip(np.searchsorted(V, lv), 2, len(V) - 3))
        sl = slice(i - 2, i + 3)                     # local least-squares slopes over 5 output points
        tt = t[sl] - t[sl].mean()
        sl_ = lambda y: float(np.dot(tt, y[sl] - y[sl].mean()) / np.dot(tt, tt))
        out.append((lv, sl_(V), sl_(th) * 1e3, sl_(u[:, 0]), sl_(u[:, 1])))
    return np.array(out)        # columns: V level, dV/dt, dtheta/dt (mrad), duC/dt, duT/dt


def jacobian(ra, rb, V):
    """J(V): d(V [kN], theta [mrad]) / d(uC, uT [mm]) from two runs, at shear V (clamped to the data)."""
    def at(r):
        return np.array([np.interp(V, r[:, 0], r[:, j]) for j in range(1, 5)])
    a, b = at(ra), at(rb)
    Y = np.array([[a[0], b[0]], [a[1], b[1]]])
    U = np.array([[a[2], b[2]], [a[3], b[3]]])
    return Y @ np.linalg.inv(U)


def main(run_a, run_b, test_csv, upto, extend, dth=0.0005, vscale=1.0):
    ra, rb = rates(run_a), rates(run_b)
    T = np.genfromtxt(test_csv, delimiter=",", skip_header=2)
    T = T[T[:, 0] <= upto + 1e-9]
    T[:, 1] *= vscale        # shifted target (digitization error study)
    vcap = min(ra[-1, 0], rb[-1, 0]) / 0.97
    if T[:, 1].max() > vcap:
        # J(V) is clamped above the data: the path cannot raise V past about vcap (e.g. run m1_wm)
        print(f"warning: target reaches {T[:, 1].max():.0f} kN but the base runs rise only to {vcap:.0f} kN; "
              "use a base run that reaches the target shear", file=sys.stderr)
    # resample the target at dth steps in rotation (keep the start: load at about zero rotation)
    ths = np.arange(0.0, T[-1, 0] + 1e-9, dth)
    Vs = np.interp(ths, T[:, 0], T[:, 1])
    if T[1, 1] > 0.1 * T[:, 1].max() and T[1, 0] < 2 * dth:   # load carried at zero rotation in the test
        ths, Vs = np.concatenate(([0.0], ths)), np.concatenate(([0.0], np.maximum(Vs, T[1, 1])))
        Vs[1] = T[1, 1]
    u = np.zeros(2)
    wps = []
    for i in range(1, len(ths)):
        J = jacobian(ra, rb, 0.5 * (Vs[i] + Vs[i - 1]))
        du = np.linalg.solve(J, [Vs[i] - Vs[i - 1], (ths[i] - ths[i - 1]) * 1e3])
        u = u + du
        wps.append(u.copy())
    # extend past the target in the direction of the last 2 mrad of path, scaled by the rotation still to go
    n = max(1, int(round(0.002 / dth)))
    last = wps[-1] - wps[-1 - n]
    scale = (extend - ths[-1]) / (ths[-1] - ths[-1 - n])
    wps.append(wps[-1] + scale * last)
    # thin the waypoints: keep every 4th (and the last two)
    keep = wps[:-2][::4] + wps[-2:]       # the end of the target and the extension, once each
    return ";".join(f"{w[0]:.2f},{w[1]:.2f}" for w in keep)


RMS_STOP = 0.05     # another pass only if the RMS shear error over the matched range exceeds 5 % of the test peak


def fit_error(run, test_csv, upto, th_min=0.002):
    """Fit of a matched run to the test curve over th_min..upto: RMS and largest |V_FE - V_test| at the test
    rotations, as fractions of the test peak shear in that range. The FE curve is used up to its own peak
    shear (or its largest rotation, if earlier): past the FE peak the model has failed (e.g. weld fracture),
    which no path can follow, so that shortfall is reported as the peak ratio, not as a path-matching error."""
    d = np.genfromtxt(run + "_vtheta.csv", delimiter=",", names=True)
    th, V = d["theta_conn"], d["V_kN"]
    v_ratio_src = V[th <= upto + 1e-9].max()      # FE peak within the test's rotation range
    k = min(int(np.argmax(th)), int(np.argmax(V)))
    th, V = np.maximum.accumulate(th[: k + 1]), V[: k + 1]
    T = np.genfromtxt(test_csv, delimiter=",", skip_header=2)
    T = T[(T[:, 0] >= th_min) & (T[:, 0] <= min(upto, th[-1]) + 1e-9)]
    err = np.interp(T[:, 0], th, V) - T[:, 1]
    peak = T[:, 1].max()
    T_all = np.genfromtxt(test_csv, delimiter=",", skip_header=2)
    return dict(peak_ratio=float(v_ratio_src / T_all[T_all[:, 0] <= upto + 1e-9, 1].max()), rms=float(np.sqrt(np.mean(err ** 2)) / peak), max=float(np.abs(err).max() / peak),
                theta_max=float(T[np.argmax(np.abs(err)), 0]), n=len(T), theta_end=float(T[-1, 0]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("run_a", help="base run A (or, with --check, the matched run)")
    ap.add_argument("run_b", nargs="?", help="base run B (not with --check)")
    ap.add_argument("test_csv")
    ap.add_argument("--upto", type=float, required=True, help="follow the test curve up to this rotation (rad)")
    ap.add_argument("--extend", type=float, help="continue the last direction to this rotation")
    ap.add_argument("--vscale", type=float, default=1.0, help="scale the target shear (e.g. 1.02)")
    ap.add_argument("--check", action="store_true", help="report the fit of run_a to the test curve and the stop rule")
    a = ap.parse_args()
    if a.check:
        f = fit_error(a.run_a, a.test_csv, a.upto)
        verdict = "stop" if f["rms"] <= RMS_STOP else "another pass"
        print(f"fit over {f['n']} test points to {f['theta_end'] * 1e3:.1f} mrad: RMS {100 * f['rms']:.1f} %, "
              f"max {100 * f['max']:.1f} % at {f['theta_max'] * 1e3:.1f} mrad (of the test peak) -> {verdict}; "
              f"FE / test peak shear {f['peak_ratio']:.2f}")
    else:
        if a.run_b is None or a.extend is None:
            ap.error("run_b and --extend are required to make a path")
        print(main(a.run_a, a.run_b, a.test_csv, a.upto, a.extend, vscale=a.vscale))
