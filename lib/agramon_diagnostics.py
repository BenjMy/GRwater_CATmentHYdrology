"""Old name of pipeline_diagnostics.py, kept so existing commands and imports keep working."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline_diagnostics as _module  # noqa: E402

sys.modules[__name__] = _module
