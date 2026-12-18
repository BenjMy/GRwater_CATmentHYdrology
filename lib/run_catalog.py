"""Old name of runs_catalog.py, kept so existing commands and imports keep working."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == "__main__":
    import runpy
    runpy.run_module("runs_catalog", run_name="__main__", alter_sys=True)
else:
    import runs_catalog as _module
    sys.modules[__name__] = _module
