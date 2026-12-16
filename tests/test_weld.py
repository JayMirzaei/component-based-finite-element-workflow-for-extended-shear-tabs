"""Checks of the fillet weld spring law (src/weld.py) against hand values of AISC 360-22 J2.4.

    .venv/bin/python -m pytest tests   (or: .venv/bin/python tests/test_weld.py)
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import weld  # noqa: E402


def test_strength_longitudinal_and_transverse():
    # 1/4 in. fillet, Xu = 482 MPa, 10 mm: 0.6 x 482 x 0.707 x 6.35 x 10 = 12 984 N; transverse x 1.5
    assert math.isclose(weld.strength(0.0, 6.35, 482.0, 10.0), 12984.0, rel_tol=1e-3)
    assert math.isclose(weld.strength(90.0, 6.35, 482.0, 10.0), 1.5 * 12984.0, rel_tol=1e-3)


def test_deformation_limits():
    dm0, du0 = weld.law_constants(0.0, 6.35)
    dm90, du90 = weld.law_constants(90.0, 6.35)
    assert math.isclose(dm0, 0.209 * 2 ** -0.32 * 6.35, rel_tol=1e-9)
    assert math.isclose(du0, 0.17 * 6.35, rel_tol=1e-9)          # capped at 0.17 D for theta = 0
    assert du90 < du0 and dm90 < dm0                              # transverse welds are stiffer and less ductile


def test_curve_monotonic_and_peak():
    c = weld.curve(0.0, 6.35, 482.0, 10.0)
    forces = [f for f, _ in c]
    assert all(b >= a for a, b in zip(forces, forces[1:]))
    assert max(forces) <= 1.002 * weld.strength(0.0, 6.35, 482.0, 10.0)


def test_spring_table_compression_branch():
    t = weld.spring_table(90.0, 6.35, 482.0, 10.0, compression_stiffness=1e6)
    elong = [d for _, d in t]
    assert elong == sorted(elong) and (0.0, 0.0) in t
    f_pos, d_pos = t[-1]
    assert math.isclose(f_pos / d_pos, 1e6)                       # bearing in compression
    assert t[0][0] < 0                                            # tension follows the weld law


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v()
    print("ok")
