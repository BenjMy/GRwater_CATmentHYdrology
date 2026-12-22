#!/usr/bin/env python3
"""
test_checkpoint.py - save / resume bookkeeping (pipeline_checkpoint.py), without CATHY or data

    python lib/test/test_checkpoint.py          # exits 0 and prints "checkpoint test OK"
"""
import argparse
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline_checkpoint import RECORD_DICTS, RECORD_LISTS, Checkpoint, fingerprint  # noqa: E402

M1, M2, M3 = pd.to_datetime(["2016-10-01", "2016-11-01", "2016-12-01"])


class FakeSimu:
    psi = 0.0

    def read_outputs(self, name):
        assert name == "psi"
        return pd.DataFrame([[0.0, 0.0], [self.psi, self.psi - 1]])


def _args(**kw):
    return argparse.Namespace(**{"pmin": -50.0, "permx": 6e-4, "path2prj": "x", "no_plots": True,
                                 "no_resume": False, **kw})


def _state():
    return SimpleNamespace(active_zones_prev=None, **{k: [] for k in RECORD_LISTS},
                           **{k: {} for k in RECORD_DICTS})


def _month(ckpt, simu, st, dt, psi, ran=True):
    mark = ckpt.mark(st)
    st.lai_history[dt] = np.full((2, 2), psi)
    st.active_zones_prev = {1, 2}
    if ran:
        simu.psi = psi
        for k in RECORD_LISTS:
            getattr(st, k).append(f"{k}-{dt:%Y%m}")
    ckpt.save_month(simu, st, dt, mark, ran)


def test_fingerprint():
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "rain.nc"
        f.write_bytes(b"a")
        base = fingerprint(_args(), [f])[0]
        assert fingerprint(_args(path2prj="y", no_plots=False), [f])[0] == base
        assert fingerprint(_args(pmin=-15.0), [f])[0] != base
        f.write_bytes(b"b")                         # same name, other content
        assert fingerprint(_args(), [f])[0] != base


def test_months_restore_and_gap():
    with tempfile.TemporaryDirectory() as tmp:
        simu, st = FakeSimu(), _state()
        ck = Checkpoint(tmp, _args())
        _month(ck, simu, st, M1, -3.0)
        _month(ck, simu, st, M2, -4.0, ran=False)   # month without forcing

        ck2, st2 = Checkpoint(tmp, _args()), _state()
        assert ck2.restore_month(st2, M1) is True
        assert ck2.restore_month(st2, M2) is False  # skipped, not missing
        assert ck2.restore_month(st2, M3) is None   # simulate from here
        assert all(getattr(st2, k) == getattr(st, k) for k in RECORD_LISTS)
        assert list(st2.lai_history) == [M1, M2] and st2.active_zones_prev == {1, 2}
        simu.psi = -9.0                             # another run's output: must not be used
        assert ck2.warm_start_psi(simu).tolist() == [-3.0, -4.0]
        assert ck2.warm_start_psi(simu).tolist() == [-9.0, -10.0]   # then CATHY's own psi


def test_unreadable_month_is_resimulated():
    with tempfile.TemporaryDirectory() as tmp:
        ck = Checkpoint(tmp, _args())
        _month(ck, FakeSimu(), _state(), M1, -3.0)
        ck._month_file(M1).write_bytes(b"broken")
        assert ck.restore_month(_state(), M1) is None


def test_spinup_other_options_no_resume_and_discard():
    with tempfile.TemporaryDirectory() as tmp:
        simu = FakeSimu()
        simu.psi = -7.0
        ck = Checkpoint(tmp, _args())
        assert ck.load_spinup() is None
        ck.save_spinup(simu, 2, 5, [{"cycle": 2, "month": 5, "psi_outlet": -7.0}])
        ck2 = Checkpoint(tmp, _args())
        assert ck2.load_spinup()[:2] == (2, 5)
        assert ck2.warm_start_psi(FakeSimu()).tolist() == [-7.0, -8.0]
        assert Checkpoint(tmp, _args(pmin=-15.0)).load_spinup() is None
        assert Checkpoint(tmp, _args(no_resume=True), resume=False).load_spinup() is None
        ck.discard()
        assert not ck.dir.exists()


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"  ok  {name}")
    print("checkpoint test OK")
