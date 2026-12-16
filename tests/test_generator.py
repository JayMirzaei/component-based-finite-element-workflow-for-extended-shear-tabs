"""Smoke test of the model generator: writes a CalculiX deck for one parametric connection (needs gmsh;
skipped without it; about 5 s).

    python -m pytest
"""
import json
import os
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, ROOT)
pytest.importorskip("gmsh")
from sheartab_cbfem import gen_springbolt  # noqa: E402


def test_generate_parametric_deck(tmp_path):
    conn = os.path.join(ROOT, "data", "connections", "p_w360x57_w460x68_3r_t9p5.json")
    out = tmp_path / "m" / "m.inp"
    gen_springbolt.main([str(out), "--conn", conn, "--set", "weld_spring=1"])
    deck = out.read_text()
    assert deck.count("*ELEMENT, TYPE=C3D10") >= 3                    # girder, tab, beam
    assert "*SPRING, ELSET=" in deck and "NONLINEAR" in deck            # bolt and weld springs
    assert "*STEP" in deck and "*END STEP" in deck
    params = json.loads((tmp_path / "m" / "params.json").read_text())
    assert abs(params["Rult"] - 98242.7) < 10.0                          # 19 mm A325, threads included
