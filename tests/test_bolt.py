"""Checks of the bolt spring law (sheartab_cbfem/bolt.py) against hand values.

    python -m pytest   (or: python tests/test_bolt.py)
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from sheartab_cbfem import bolt  # noqa: E402


def test_ultimate_shear():
    # 19 mm A325 bolt, Fu = 825 MPa, threads in the shear plane: 0.60 x 0.70 x 825 x 283.53 = 98 243 N
    assert math.isclose(bolt.ultimate_shear(19.0, 825.0), 98242.7, rel_tol=1e-4)
    assert math.isclose(bolt.ultimate_shear(19.0, 825.0, threads_in_shear_plane=False),
                        98242.7 / 0.7, rel_tol=1e-4)


def test_crawford_kulak():
    R = 100e3
    assert bolt.crawford_kulak(0.0, R) == 0.0
    # at the fracture deformation 0.34 in: (1 - e^-3.4)^0.55 = 0.9815
    assert math.isclose(bolt.crawford_kulak(bolt.FRACTURE_DEFORMATION, R), 0.9815 * R, rel_tol=1e-3)
    assert math.isclose(bolt.crawford_kulak(1.0, R), 0.5394 * R, rel_tol=1e-3)     # (1 - e^-0.394)^0.55
    assert math.isclose(bolt.FRACTURE_DEFORMATION, 8.636, rel_tol=1e-9)


def test_friction_clearance_bearing():
    R, gap = 98.2e3, 2.0
    Fs = 0.30 * 10.6e3                                                 # slip force 3180 N
    assert math.isclose(bolt.force(0.05, R, gap, gap), Fs / 2)         # elastic friction branch (slip at 0.1 mm)
    assert math.isclose(bolt.force(1.0, R, gap, gap), Fs)              # slipped, inside the clearance
    assert math.isclose(bolt.force(3.0, R, gap, gap), Fs + bolt.crawford_kulak(1.0, R))   # bearing
    assert math.isclose(bolt.force(-3.0, R, gap, gap), -bolt.force(3.0, R, gap, gap))      # symmetric
    # a bolt that starts in bearing (gap 0) on the negative side
    assert math.isclose(bolt.force(-1.0, R, 0.0, 2 * gap), -(Fs + bolt.crawford_kulak(1.0, R)))


def test_spring_table():
    R = 98.2e3
    t = bolt.spring_table(R, 0.0, 4.0)
    forces, elong = [f for f, _ in t], [d for _, d in t]
    assert elong == sorted(elong) and (0.0, 0.0) in t
    assert all(b >= a for a, b in zip(forces, forces[1:]))             # monotonic: no softening
    assert max(forces) < R + 0.30 * 10.6e3 + 200.0                      # bearing + friction + end extension
    assert elong[-1] == 200.0 and elong[0] == -200.0


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v()
    print("ok")
