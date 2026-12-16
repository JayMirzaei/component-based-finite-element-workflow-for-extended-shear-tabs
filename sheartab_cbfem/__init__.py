"""Component-based finite element (CBFEM) workflow for extended beam-to-girder shear tab connections.

Modules
  bolt            bolt spring law: friction, hole clearance and Crawford-Kulak bearing (no dependencies but numpy)
  weld            fillet weld spring law of AISC 360 J2.4 (Lesik and Kennedy) and weld-line discretization
  gen_springbolt  model generator: gmsh geometry and mesh, bolt and weld springs, supports, loading, CalculiX deck
  gen_sheartab    earlier generator with solid bolts and contact; shared geometry layout
  fem             gmsh mesh to CalculiX deck helpers

The generator modules need gmsh; bolt and weld need only numpy. Units: N, mm, MPa.
"""
from . import bolt, weld

__version__ = "0.1.0"
__all__ = ["bolt", "weld", "__version__"]
