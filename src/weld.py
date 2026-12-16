"""Wrapper kept so that the scripts in src/ and src/run.sh work without installing the package:
the code is in sheartab_cbfem/weld.py."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheartab_cbfem.weld import *  # noqa: E402,F401,F403
