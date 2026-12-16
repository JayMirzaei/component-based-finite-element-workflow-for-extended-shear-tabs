"""Wrapper kept so that the scripts in src/ and src/run.sh work without installing the package:
the code is in sheartab_cbfem/gen_springbolt.py."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheartab_cbfem.gen_springbolt import *  # noqa: E402,F401,F403
from sheartab_cbfem.gen_springbolt import main  # noqa: E402

if __name__ == "__main__":
    main()
