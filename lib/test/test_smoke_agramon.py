#!/usr/bin/env python3
"""
test_smoke_agramon.py - quick assertion-based smoke test of the pure Agramon helpers
====================================================================================
No pyCATHY, no data files, no simulation: runs in a few seconds and checks the
logic the paper results depend on (LAI -> vegetation class, SCF labels, ETa
artefact floor, scenario folder names, Ks conversions / recovery).

    python lib/test/test_smoke_agramon.py          # exits 0 and prints "smoke test OK"

`geoutils` (needed only to import runs_log) is stubbed when not installed.
"""
import argparse
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd

LIB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LIB))
sys.path.insert(0, str(LIB / "utils"))

try:                                    # geoutils is a private dependency
    import geoutils  # noqa: F401
except ImportError:
    stub = types.ModuleType("geoutils")
    stub.uCATHY = types.SimpleNamespace()
    sys.modules["geoutils"] = stub

# heavy / private dependencies of the data-loading modules: stub whichever are missing so the
# pure helpers stay testable anywhere (a real install is used when present)
from unittest import mock  # noqa: E402

for _m in ("pyvista", "rioxarray", "geopandas", "scipy", "scipy.ndimage", "pyCATHY",
           "pyCATHY.meshtools", "pyCATHY.cathy_tools", "pyCATHY.cathy_utils", "pyCATHY.petro",
           "pyCATHY.plotters", "pyCATHY.importers", "rasterio", "shapely", "imageio"):
    try:
        __import__(_m)
    except ImportError:
        sys.modules[_m] = mock.MagicMock()

try:                                    # Agramon_utils pulls a long chain of optional packages
    import utils.Agramon_utils  # noqa: F401
except Exception:                       # noqa: BLE001  (any import-time failure)
    sys.modules["utils.Agramon_utils"] = mock.MagicMock()

import pipeline_config as C                      # noqa: E402
from pipeline_checks import apply_eta_artefact_floor   # noqa: E402
from pipeline_lai import lai_to_veg_map          # noqa: E402
from runs_log import build_scenario_dirname      # noqa: E402
import ks_fire_utils as K                       # noqa: E402
import run_paper_scenarios as RP                # noqa: E402
import run_batch as SR                    # noqa: E402
import runs_clean_log as CL                          # noqa: E402
import pipeline_ks as AK                         # noqa: E402
import pipeline_spinup as SP                     # noqa: E402
import pipeline_diagnostics as DG                # noqa: E402
import pipeline_mesh as MS                       # noqa: E402
from pipeline_forcing import subset_atmbc_for_month  # noqa: E402
from pipeline_config import feddes_params_from_args, zroot_factors_from_args  # noqa: E402
from datetime import datetime                   # noqa: E402


def test_config():
    assert C.N_VEG_CLASSES == len(C.LAI_THRESHOLDS) + 1 == 5
    assert sorted(C.ZROOT_FACTORS) == list(range(1, C.N_VEG_CLASSES + 1))
    assert C.scf_type("0") == 0.0 and C.scf_type("1") == 1.0
    for bad in ("-0.1", "1.5"):
        try:
            C.scf_type(bad)
        except argparse.ArgumentTypeError:
            pass
        else:
            raise AssertionError(f"--scf {bad} must be rejected")
    assert "Feddes" in C.scf_label_for(1.0) and "PMIN" in C.scf_label_for(0.0)
    assert "blend" in C.scf_label_for(0.5)


def test_lai_to_veg_map():
    simu = types.SimpleNamespace(hapin={"N": 6, "M": 1})
    assert C.LAI_THRESHOLDS == C.LAI_THRESHOLDS_DEFAULT == [0.25, 0.35, 0.45, 0.55]
    lai = np.array([[0.0, 0.25, 0.26, 0.35, 0.45, 0.6]])
    veg, remap = lai_to_veg_map(simu, lai)
    # thresholds are upper-inclusive: LAI == 0.25 stays in class 1
    assert veg.tolist() == [[1, 1, 2, 2, 3, 5]], veg
    assert remap == {c: c for c in range(1, 6)}, "remap must be the fixed identity"
    veg2, _ = lai_to_veg_map(simu, np.full((1, 6), 3.0))
    assert (veg2 == 5).all(), "all-dense field -> class 5, soil table size unchanged"
    # explicit thresholds (CLI --lai-thresholds) win over the default
    veg3, _ = lai_to_veg_map(simu, np.array([[0.0, 1.0, 1.01, 1.5, 2.0, 2.6]]),
                             C.LEGACY_LAI_THRESHOLDS)
    assert veg3.tolist() == [[1, 1, 2, 2, 3, 5]], veg3
    for bad in ([0.1, 0.2, 0.3], [0.3, 0.2, 0.4, 0.5]):
        try:
            lai_to_veg_map(simu, lai, bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"thresholds {bad} must be rejected")
    assert C.lai_thresholds_key([0.25, 0.35, 0.45, 0.55]) == "0.25,0.35,0.45,0.55"
    import runs_registry as REG
    import hyp_common as HC
    assert REG.LEGACY_LAI_KEY == HC.LEGACY_LAI_KEY == C.lai_thresholds_key(C.LEGACY_LAI_THRESHOLDS)


def test_nofire_lai():
    """--lai-scenario nofire: pre-fire months untouched, post-fire = pre-fire monthly climatology."""
    import xarray as xr
    from pipeline_lai import nofire_lai
    t = pd.date_range("2018-01-01", "2021-12-01", freq="MS")
    vals = np.where(np.asarray(t < "2020-07-01")[:, None, None], 0.4 + 0.1 * (np.asarray(t.month)[:, None, None] == 5), 0.1)
    vals = np.broadcast_to(vals, (len(t), 2, 3)).copy()
    vals[t.get_loc(pd.Timestamp("2019-05-01")), 0, 0] = 0.7         # one odd pre-fire May pixel
    ds = xr.Dataset({"LAI": (("time", "y", "x"), vals)}, coords={"time": t, "y": [1.0, 0.0], "x": [0.0, 1.0, 2.0]})
    nf = nofire_lai(ds, "2020-07-01")
    pre = t < "2020-07-01"
    assert np.array_equal(nf.LAI.values[pre], ds.LAI.values[pre]), "pre-fire months must not change"
    may21 = nf.LAI.sel(time="2021-05-01").values
    assert np.isclose(may21[0, 0], (0.5 + 0.7 + 0.5) / 3) and np.isclose(may21[1, 2], 0.5), may21
    assert np.allclose(nf.LAI.sel(time="2021-08-01").values, 0.4)
    assert nf.LAI.attrs["lai_scenario"] == "nofire" and np.allclose(ds.LAI.sel(time="2021-08-01"), 0.1)
    try:
        nofire_lai(ds, "2017-01-01")
    except ValueError:
        pass
    else:
        raise AssertionError("no pre-fire data must raise")
    assert C.lai_scenario_key("observed", "2020-07-01") == "observed"
    assert C.lai_scenario_key("nofire", "2020-07-01") == "nofire@2020-07-01"
    import runs_registry as REG
    base = {"PMIN": -50.0, "watershed_nb": 3}
    assert REG.param_hash({**base, "lai_scenario": "observed"}) == REG.param_hash(base)
    assert REG.param_hash({**base, "lai_scenario": "nofire@2020-07-01"}) != REG.param_hash(base)


def test_hyp5_control_variant():
    """hyp5_nofire: the 'nofire' variant is the control of the recovery metrics, not a compared run."""
    import tempfile
    import hyp_common as H
    h = H.load_hypotheses()["hyp5_nofire"]
    assert [v.name for v in h.variants] == ["burned", "nofire"] and h.validation["control_variant"] == "nofire"
    assert "control_variant" not in H.load_hypotheses()["hyp4_SW"].validation, "override is per hypothesis"
    cmd = H.variant_command(h, h.variants[1], Path("/tmp/s"))
    assert cmd[cmd.index("--lai-scenario") + 1] == "nofire"
    study = Path(tempfile.mkdtemp()) / "hyp5_nofire"
    H.save_manifest(study, {n: {"status": "ok", "sim_dir": f"/fake/{n}", "group": "", "returncode": 0}
                            for n in ("burned", "nofire")})
    t = pd.date_range("2019-01-01", "2021-12-01", freq="MS")
    def loader(sim_dir, area):
        burned = str(sim_dir).endswith("burned")
        post = (t >= "2020-07-01") & burned
        eta = np.where(post, 15.0, 30.0)
        f = pd.DataFrame({"precip_mm": 40.0, "eta_mm": eta, "recharge_mm": 1.0, "sw_mean": 0.3,
                          "runoff_m3": 0.0, "runoff_mm": np.nan}, index=t)
        f["residual_mm"] = f["precip_mm"] - f["eta_mm"] - f["recharge_mm"]
        f["residual_runoff_mm"] = np.nan
        f["eta_mm_day"] = f["eta_mm"] / t.days_in_month
        f["recharge_mm_day"] = f["recharge_mm"] / t.days_in_month
        return f, []
    b = H.balance_study(h, study, loader=loader)
    rec = b["recovery"]
    assert b["control"] is not None and set(rec["variant"]) == {"burned"}, (rec, b["notes"])
    eta = rec[rec["variable"] == "eta_mm_day"].iloc[0]
    assert np.isnan(eta["recovery_months"]) and eta["deficit"] > 0


def test_lai_classes_used_at_agramon():
    """Regression (todo_ben: 'wrong monthly LAI in veg_map_2016_monthly'): with the old
    [1, 1.5, 2, 2.5] thresholds every Agramon cell was class 1 in every month, so LAI never
    changed ZROOT/Feddes. Synthetic check always; real lai_monthly.nc when it is present."""
    simu = types.SimpleNamespace(hapin={"N": 50, "M": 1})
    lai = np.linspace(0.1, 0.7, 50)[None, :]            # observed Agramon 5-95 % range
    assert len(np.unique(lai_to_veg_map(simu, lai)[0])) == 5
    assert np.unique(lai_to_veg_map(simu, lai, C.LEGACY_LAI_THRESHOLDS)[0]).tolist() == [1]
    nc = LIB.parent / "data" / "biophysical" / "agramon" / "input" / "lai_monthly.nc"
    try:
        import xarray as xr
        da = xr.open_dataset(nc)["LAI"]
    except Exception:                                   # no xarray / file: synthetic check only
        return
    for year, n_min in ((2016, 3), (2023, 2)):          # pre-fire and post-fire
        vals = da.sel(time=str(year)).values
        vals = vals[np.isfinite(vals)][None, :]
        s = types.SimpleNamespace(hapin={"N": vals.shape[1], "M": 1})
        assert len(np.unique(lai_to_veg_map(s, vals)[0])) >= n_min, year
    pre = da.sel(time="2016").median().item()
    post = da.sel(time="2023").median().item()
    assert pre > post, "burned catchment: post-fire median LAI must be lower"


def _et_month(eta):
    return pd.DataFrame({"time_sec": [0.0, 86400.0], "SURFACE NODE": [1, 1],
                         "ACT. ETRA": eta})


def test_eta_artefact_floor():
    etp = np.full((2, 1), 4e-8)                 # m/s
    t = [0.0, 86400.0]
    idx = np.array([0, 1])
    # day 0: rain > ETp, ETa collapsed to 0 (artefact) -> floored at ETp
    rain = np.array([[8e-8], [0.0]])
    df, n_art, _ = apply_eta_artefact_floor(_et_month([0.0, 3e-8]), t, etp, rain, idx)
    assert n_art == 1
    assert np.isclose(df["ACT. ETRA_patched"].iloc[0], 4e-8), "artefact -> ETp"
    assert df["ACT. ETRA"].iloc[0] == 0.0, "raw column untouched"
    # day 1: no rain, default 'gross' -> soil-limited ETa kept; 'etp' -> ETp; 'off' -> raw value kept
    assert np.isclose(df["ACT. ETRA_patched"].iloc[1], 3e-8)
    df_etp, _, _ = apply_eta_artefact_floor(_et_month([0.0, 3e-8]), t, etp, rain, idx,
                                            net_neg_mode="etp")
    assert np.isclose(df_etp["ACT. ETRA_patched"].iloc[1], 4e-8)
    df_off, _, _ = apply_eta_artefact_floor(_et_month([0.0, 3e-8]), t, etp, rain, idx,
                                            net_neg_mode="off")
    assert np.isclose(df_off["ACT. ETRA_patched"].iloc[1], 3e-8)
    # 'gross': min(ETp, raw + rain); soil-limited cell stays below ETp
    df_g, _, _ = apply_eta_artefact_floor(_et_month([0.0, 1e-8]), t, etp, rain, idx,
                                          net_neg_mode="gross")
    assert np.isclose(df_g["ACT. ETRA_patched"].iloc[1], 1e-8)
    # light rain (1e-8 < ETp): evaporated rain is added back, capped at ETp
    light = np.array([[1e-8], [1e-8]])
    df_l, _, _ = apply_eta_artefact_floor(_et_month([1e-8, 3.5e-8]), t, etp, light, idx)
    assert np.allclose(df_l["ACT. ETRA_patched"], [2e-8, 4e-8])
    try:
        apply_eta_artefact_floor(_et_month([0.0, 0.0]), t, etp, rain, idx, net_neg_mode="bad")
    except ValueError:
        pass
    else:
        raise AssertionError("invalid net_neg_mode must raise")
    # empty month: returns a patched column without crashing
    none = pd.DataFrame({"time_sec": [], "SURFACE NODE": [], "ACT. ETRA": []})
    empty, a, b = apply_eta_artefact_floor(none, [], etp, rain, idx)
    assert len(empty) == 0 and (a, b) == (0, 0) and "ACT. ETRA_patched" in empty


def test_scenario_dirname():
    n = build_scenario_dirname(7, 2, 0.0, -1e-6, False, 3, -3.0, "wt")
    assert n == "scenario_7_plot2_outlet-closed_bottom-free_spinup-on3c_pmin-m3_ic-wt", n
    n2 = build_scenario_dirname(1, 3, -1e-6, 0.0, True, 0, -1e35, "pressure", "forcing-etpts-wet-fid3")
    assert n2.startswith("scenario_1_plot3_outlet-free_bottom-closed_spinup-off_")
    assert n2.endswith("_ic-pressure_forcing-etpts-wet-fid3"), n2
    assert build_scenario_dirname(1, 1, 0, 0, True, 0, -50, "wt") != \
        build_scenario_dirname(1, 1, 0, 0, True, 0, -50, "pressure"), "IC mode must differ"


def test_ks_utils():
    assert np.isclose(K.m_s_to_mm_hr(K.mm_hr_to_m_s(43.8)), 43.8)
    assert np.isclose(K.mm_hr_to_m_s(1.0), 1 / 3.6e6), "1 mm/hr = 2.778e-7 m/s"
    # logistic recovery is monotonic and bounded by the anchors
    v = [K.logistic_recovery(t, 16.2, 43.8, 1.0) for t in (-5, 0, 1, 5, 50)]
    assert all(a < b for a, b in zip(v, v[1:])) and 16.2 < v[0] and v[-1] <= 43.8 + 1e-9
    assert np.isclose(K.logistic_recovery(0, 16.2, 43.8, 1.0), (16.2 + 43.8) / 2)
    # LAI -> Ks linear map, clipped at the anchors
    f = lambda lai, clip=True: K.ks_from_lai_linear(lai, 0.0, 2.0, 16.2, 43.8, clip)
    assert np.isclose(f(0.0), 16.2) and np.isclose(f(2.0), 43.8) and np.isclose(f(1.0), 30.0)
    assert f(5.0) == 43.8 and f(-1.0) == 16.2 and f(5.0, clip=False) > 43.8
    try:
        K.ks_from_lai_linear(1.0, 1.0, 1.0, 1.0, 2.0)
    except ValueError:
        pass
    else:
        raise AssertionError("lai_ul == lai_ll must raise")


def test_paper_scenarios():
    sc = RP.load_config(RP.DEFAULT_CONFIG)
    assert len(sc) >= 10 and all(s.args for s in sc.values())
    good = RP.expand(sc["paper_good"])
    assert len(good) == 3, "paper_good must run all three Ks values (old shell recipe ran one)"
    assert [c[c.index("--permx") + 1] for c in good] == ["1e-4", "6e-4", "1e-3"]
    assert good[0][good[0].index("--pmin") + 1:good[0].index("--pmin") + 3] == ["-50", "-1e35"]
    z = RP.expand(sc["baseline_zroot_dem3"])
    assert len(z) == 2 and z[1][z[1].index("--zroot-factors") + 1:][:5] == ["2.5"] * 5
    assert RP._flag("force", True) == ["--force"] and RP._flag("force", False) == []
    assert [s.name for s in RP.select(sc, None, [])] == ["paper_good"], "default tag = paper"
    assert "paper_good" not in [s.name for s in RP.select(sc, ["all"], ["paper"])]
    try:
        RP.select(sc, ["nope"], [])
    except SystemExit:
        pass
    else:
        raise AssertionError("unknown scenario must stop")

def test_scenario_runner():
    """Python batch runner (replaces the shell runner): expansion, driver command, skip check."""
    cfg = SR.parse_args("--dem-plot 1 3 --pmin -15 -1e35 --outlet both --spinup both --ic both".split())
    runs = SR.expand_runs(cfg)
    assert len(runs) == 2 * 2 * 2 * 1 * 2 * 2           # plot x pmin x outlet x bottom x spinup x ic
    assert runs[0].plot == "1" and runs[0].pmin == "-15" and runs[-1].plot == "3"
    c = SR.driver_command(cfg, SR.Run("3", "-1e35", "free", "closed", "on", "wt", "-1e-6", "0", "on_3cycles"))
    assert "--pmin=-1e35" in c and "--outlet-flux=-1e-6" in c and "--bottom-flux=0" in c
    assert c[c.index("--spinup-cycles") + 1] == "3" and "--no-spinup" not in c
    z = SR.parse_args("--zroot-factors 0.3 0.6 2.0 3.0 5.0 --pmin=-50 --permx 6e-4 --force".split())
    assert z.lists["zroot_factors"] == ["0.3", "0.6", "2.0", "3.0", "5.0"] and z.flags["force"]
    assert z.lists["pmin"] == ["-50"]
    for bad in (["--pmin", "abc"], ["--dem-plot", "14"], ["--zroot-factors", "1", "2"],
                ["--outlet", "half"], ["--scf", "2"], ["--nope"], ["--permx-bottom", "1e-5"]):
        try:
            SR.parse_args(bad)
        except SystemExit:
            pass
        else:
            raise AssertionError(f"{bad} must be rejected")
    # every TOML scenario still expands into valid runner calls
    for sc in RP.load_config(RP.DEFAULT_CONFIG).values():
        for call in RP.expand(sc):
            assert SR.expand_runs(SR.parse_args(call))
    # skip-if-done: logged parameters AND finished outputs; factors logged with "{v:g}"
    import tempfile
    import pandas as pd
    tmp = Path(tempfile.mkdtemp())
    log, prj = tmp / "log.csv", tmp / "prj"
    pd.DataFrame([{"sim_index": 7, "start_year": 2016, "end_year": 2026, "ZROOT": 1.0, "PMIN": -50.0,
                   "SCF": 1.0, "watershed_nb": 3, "withLAI": 1, "outlet_flux": 0.0, "bottom_flux": 0.0,
                   "spinup": "off", "ic_mode": "pressure", "zroot_factors": "0.3,0.6,2,3,5",
                   "permx": 6e-4, "permy_ratio": 1.0, "permz_ratio": 1.0, "forcing_mode": "etp_ts",
                   "etp_ts_column": "ET_0_wet", "etp_ts_feature_id": 2, "ks_fire": "off",
                   "lai_thresholds": "0.25,0.35,0.45,0.55", "ivert": 0}]).to_csv(log, index=False)
    argv = ["--dem-plot", "3", "--pmin", "-50", "--ic", "pressure", "--permx", "6e-4", "--zroot-factors",
            "0.3", "0.6", "2.0", "3.0", "5.0", "--log-file", str(log), "--path2prj", str(prj)]
    cfg = SR.parse_args(argv)
    run = SR.expand_runs(cfg)[0]
    assert SR.skip_status(cfg, run) is None, "logged but outputs missing -> must run"
    out = prj / "outputs" / "scenario_7_plot3_x"
    out.mkdir(parents=True)
    for f in ("et", "psi", "sw"):
        (out / f"{f}_output.nc").touch()
    assert SR.skip_status(cfg, run) == str(out)
    assert SR.skip_status(SR.parse_args(argv + ["--force"]), run) is None
    for other in (["--scf", "0"], ["--permx", "1e-3"], ["--etp-ts-feature-id", "9"],
                  ["--permx-bottom", "1e-5", "--ks-layer-depth", "0.5"],
                  ["--ks-fire-mode", "lai", "--ks-fire-ll", "1e-5", "--ks-fire-ul", "6e-4"],
                  ["--lai-thresholds", "0.2", "0.3", "0.4", "0.5"]):
        c2 = SR.parse_args(argv + other)
        assert SR.skip_status(c2, SR.expand_runs(c2)[0]) is None, other
    c3 = SR.parse_args(argv + ["--lai-thresholds", "0.25", "0.35", "0.45", "0.55"])
    assert SR.skip_status(c3, SR.expand_runs(c3)[0]) == str(out), "explicit default thresholds match"
    assert "--lai-thresholds" in SR.driver_command(c3, run)
    # a row logged before the ivert column has the old flat-base mesh and is never reused
    row = pd.read_csv(log)
    row.drop(columns="ivert").to_csv(log, index=False)
    assert SR.skip_status(cfg, run) is None, "flat-base run must be rerun"
    row.to_csv(log, index=False)
    # a row logged before the lai_thresholds column (legacy 1/1.5/2/2.5) is never reused
    pd.read_csv(log).drop(columns="lai_thresholds").to_csv(log, index=False)
    assert SR.skip_status(cfg, run) is None, "legacy-threshold run must be rerun"
    c5 = SR.parse_args(argv + ["--lai-scenario", "nofire"])
    assert SR.skip_status(c5, SR.expand_runs(c5)[0]) is None, "no-fire run is not the observed one"
    assert "--lai-scenario" in SR.driver_command(c5, run)
    c4 = SR.parse_args(argv + ["--lai-thresholds", "1", "1.5", "2", "2.5"])
    assert SR.skip_status(c4, SR.expand_runs(c4)[0]) == str(out), "legacy thresholds asked explicitly"


def test_clean_log():
    """Rows whose scenario folder is gone are removed (text kept as is, backup written)."""
    import json
    import tempfile
    tmp = Path(tempfile.mkdtemp())
    prj, log = tmp / "prj", tmp / "simulation_log.csv"
    for n in (0, 1, 2, 10):
        d = prj / "outputs" / f"scenario_{n}_x"
        d.mkdir(parents=True)
        if n != 2:                                   # run 2 never finished
            for f in CL.REQUIRED:
                (d / f).touch()
    (prj / "outputs" / "scenario_99_orphan").mkdir()
    text = 'sim_index,PMIN,zf\n0,-15,"0.3,2"\n1,-1e35,\n2,-5,\n3,-9,\n10,-1,x\n,-3,\n'
    log.write_text(text)
    man = tmp / "manifest.json"
    man.write_text(json.dumps({"a": {"sim_dir": str(prj / "outputs" / "scenario_1_x")},
                               "b": {"sim_dir": str(prj / "outputs" / "scenario_3_gone")}}))
    r = CL.clean_log(log, prj, dry_run=True, manifest=man)
    assert r.removed == [3] and r.orphans == ["scenario_99_orphan"] and r.unreadable == 1
    assert log.read_text() == text and not r.written, "dry run must not touch anything"
    r = CL.clean_log(log, prj, manifest=man)
    assert r.written and r.backup.read_text() == text
    assert log.read_text() == 'sim_index,PMIN,zf\n0,-15,"0.3,2"\n1,-1e35,\n2,-5,\n10,-1,x\n,-3,\n'
    assert list(json.loads(man.read_text())) == ["a"] and r.manifest_removed == ["b"]
    r = CL.clean_log(log, prj, incomplete=True, backup=False)
    assert r.removed == [2] and r.incomplete == [2]
    assert CL.clean_log(log, prj).removed == [], "nothing left to clean"
    assert CL.main(["--log-file", str(log), "--path2prj", str(prj), "--dry-run"]) == 0
    try:
        CL.clean_log(tmp / "missing.csv", prj)
    except FileNotFoundError:
        pass
    else:
        raise AssertionError("missing log must raise")


def _ks_args(argv):
    p = argparse.ArgumentParser()
    K.add_ks_fire_args(p)
    p.set_defaults(ks_fire_date=AK.FIRE_DATE_DEFAULT)
    return p.parse_args(argv)


def test_ks_time_mode_prefire_is_unburned():
    """Regression: compute_permx_for_month(time) used ks_ll before the fire (synthetic runs
    were treating pre-fire months as burned)."""
    from datetime import datetime as dt_
    cfg = K.KsFireConfig(mode="time", fire_date=dt_(2020, 7, 1), ks_ll=1.0, ks_ul=4.0, r_ks=3.0)
    assert K.compute_permx_for_month(cfg, dt_(2020, 1, 1)) == 4.0      # before: unburned
    assert K.compute_permx_for_month(cfg, dt_(2020, 6, 30)) == 4.0
    assert K.compute_permx_for_month(cfg, dt_(2020, 7, 1)) == 1.0      # fire day: burned minimum
    a, b = (K.compute_permx_for_month(cfg, dt_(2020, m, 1)) for m in (9, 12))
    assert 1.0 < a < b < 4.0                                           # recovering


def test_agramon_ks():
    mm = K.mm_hr_to_m_s
    lai = np.array([[1.0, 2.0], [np.nan, 3.0]])
    off = AK.ks_config_from_args(_ks_args([]))
    assert AK.ks_for_month(off, datetime(2021, 1, 1), lai, 1e-4) == 1e-4, "off -> static permx"
    assert AK.ks_for_month(off, datetime(2021, 1, 1), lai, None) is None
    # time mode: unburned before the fire, burned minimum at the fire, recovering after
    a = _ks_args(["--ks-fire-mode", "time", "--ks-fire-preset", "overall_average"])
    cfg = AK.ks_config_from_args(a)
    pre = AK.ks_for_month(cfg, datetime(2019, 6, 1), lai, None)
    at = AK.ks_for_month(cfg, datetime(2020, 7, 1), lai, None)
    post = AK.ks_for_month(cfg, datetime(2023, 7, 1), lai, None)
    assert np.isclose(pre, mm(37.5)) and np.isclose(at, mm(13.0)), (pre, at)
    assert at < post <= pre + 1e-12, "Ks recovers after the fire, never above unburned"
    assert AK.ks_tag(a) == "ks-time-overall_average" and AK.ks_tag(_ks_args([])) == ""
    # lai mode: domain-mean LAI (NaN ignored) mapped linearly onto the anchors
    a = _ks_args(["--ks-fire-mode", "lai", "--ks-fire-ll", "1e-6", "--ks-fire-ul", "1e-5",
                  "--ks-fire-lai-ll", "0", "--ks-fire-lai-ul", "4"])
    cfg = AK.ks_config_from_args(a)
    assert np.isclose(AK.ks_for_month(cfg, datetime(2021, 1, 1), lai, None), 1e-6 + 9e-6 * 2.0 / 4)
    assert AK.ks_for_month(cfg, datetime(2019, 1, 1), lai, None) == 1e-5, "pre-fire -> unburned"
    assert "mode=lai" in AK.ks_banner_label(cfg)
    # run key: identifies the setup in the CSV log / shell skip-if-done check
    assert AK.ks_key(_ks_args([])) == "off" and AK.ks_key_from_argv([]) == "off"
    k1 = AK.ks_key_from_argv(["--ks-fire-mode=time", "--ks-fire-preset=median"])
    k2 = AK.ks_key_from_argv(["--ks-fire-mode=time", "--ks-fire-preset=overall_average"])
    k3 = AK.ks_key_from_argv(["--ks-fire-mode=time", "--ks-fire-preset=median",
                              "--ks-fire-date=2020-08-01"])
    assert len({k1, k2, k3, "off"}) == 4 and k1.startswith("time|preset=median|date=2020-07-01")
    assert AK.ks_key(_ks_args(["--ks-fire-mode", "time", "--ks-fire-preset", "median"])) == k1
    # incomplete configs fail at startup, not at the first month
    for bad in (["--ks-fire-mode", "time"], ["--ks-fire-mode", "lai", "--ks-fire-ul", "1e-5"]):
        try:
            AK.ks_config_from_args(_ks_args(bad))
        except ValueError:
            pass
        else:
            raise AssertionError(f"{bad} must raise")


def test_moved_helpers():
    """Functions moved out of the main script (REFACTORING 2.3-2.6) keep their behaviour."""
    # spin-up year: skip an incomplete first year (satellite forcing starts in October)
    v = pd.date_range("2016-10-01", "2019-12-31", freq="MS")
    assert SP.pick_default_spinup_year(v.values) == 2017
    assert callable(SP.run_spinup) and callable(DG.save_forcing_diagnostics)
    ns = argparse.Namespace(zroot_factors=[0.3, 0.6, 2.0, 3.0, 5.0])
    assert zroot_factors_from_args(ns) == {1: 0.3, 2: 0.6, 3: 2.0, 4: 3.0, 5: 5.0}
    fp = feddes_params_from_args(argparse.Namespace(
        feddes_crop=None, pcana=5.0, pcref=None, pcwlt=None, pz=None, omgc=None))
    assert fp["pcana"] == 5.0 and fp["pcref"] is None and fp["feddes_crop"] is None, fp
    assert callable(subset_atmbc_for_month)


def test_smooth_dem():
    if isinstance(sys.modules.get("scipy.ndimage"), mock.MagicMock):
        print("  (skipped: scipy not installed)")
        return
    dem = np.arange(36, dtype=float).reshape(6, 6)
    dem[0, :2] = np.nan
    dem[5, 4:] = np.nan
    assert MS.smooth_dem(dem, 0) is dem, "sigma <= 0 is a no-op"
    out = MS.smooth_dem(dem, 1.0)
    assert out.shape == dem.shape and np.array_equal(np.isnan(out), np.isnan(dem)), "mask unchanged"
    assert not np.array_equal(out[~np.isnan(out)], dem[~np.isnan(dem)]), "values do change"
    assert np.nanmin(dem) <= np.nanmin(out) and np.nanmax(out) <= np.nanmax(dem), "no overshoot"
    flat = np.full((4, 4), 7.0)
    flat[0, 0] = np.nan
    assert np.allclose(np.nan_to_num(MS.smooth_dem(flat, 2.0), nan=7.0), 7.0), "flat stays flat"


def test_forcing_mode():
    import warnings
    fm = C.ForcingMode.from_name("etp")
    assert (fm.use_etp, fm.use_etp_ts, fm.label) == (True, False, C.FORCING_LABELS["etp"])
    ts = C.ForcingMode.from_name("etp_ts")
    assert ts.use_etp and ts.use_etp_ts and ts.name == "etp_ts"
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        era = C.ForcingMode.from_name("era5")
        assert not era.use_etp and not era.use_etp_ts
        assert any(issubclass(x.category, DeprecationWarning) for x in w), "era5 is deprecated"
        w.clear()
        C.ForcingMode.from_name("era5", warn=False)
        assert not w
    try:
        C.ForcingMode.from_name("nope")
    except ValueError:
        pass
    else:
        raise AssertionError("unknown forcing must raise")
    try:
        fm.name = "etp_ts"                       # immutable: no hidden global-style mutation
    except Exception:                            # noqa: BLE001 (FrozenInstanceError)
        pass
    else:
        raise AssertionError("ForcingMode must be frozen")
    assert C.FORCING_MODE_DEFAULT in C.FORCING_LABELS


def test_results_plotter_split():
    """plot_results_shared (REFACTORING 2.11) is a facade over plot_*.py: same names, same objects,
    and a figure that crosses two modules (plot_maps -> plot_common helpers) really renders."""
    import tempfile
    import matplotlib
    matplotlib.use("Agg")
    import plot_results_shared as RP
    import plot_common, plot_maps, plot_monthly, plot_hydro_xr, plot_eta
    for name, mod in (("plot_recharge_bar", plot_maps), ("plot_hydro_xr_monthly", plot_monthly),
                      ("plot_hydro_xr", plot_hydro_xr), ("plot_eta_total", plot_eta),
                      ("add_fire_vline", plot_common), ("FIRE_DATE", plot_common)):
        assert getattr(RP, name) is getattr(mod, name), name
    assert RP._infer_time_dim.__module__ == "plot_common", "last definition wins (as before the split)"
    assert RP.CMAP_ET == "YlGnBu" and RP.DEFAULT_ET_VAR == "ACT. ETRA_patched"
    idx = pd.date_range("2020-01-31", periods=12, freq="ME")   # month-end, as the callers pass
    with tempfile.TemporaryDirectory() as d:
        RP.plot_recharge_bar(pd.Series(np.arange(12.0), index=idx), Path(d), dpi=40)
        assert (Path(d) / "recharge_LAI_loop.png").stat().st_size > 1000


def test_dem_empty_polygon_regression():
    """Regression for the '--dem-plot 2 crashes' bug (REFACTORING.md): a polygon whose clip holds
    no valid DEM pixel used to die with 'zero-size array to reduction operation minimum';
    it must now raise a ValueError that names the cause. Needs real rasterio/rioxarray/geopandas."""
    import tempfile
    for m in ("rasterio", "rioxarray", "geopandas"):
        if isinstance(sys.modules.get(m), mock.MagicMock):
            print(f"  (skipped: {m} not installed)")
            return
    import geopandas as gpd
    import rasterio
    from rasterio.transform import from_origin
    from shapely.geometry import box

    x0, y0, res, n = 600000.0, 4400000.0, 5.0, 30
    dem = np.full((n, n), np.nan, dtype="float32")
    dem[:, :15] = 100 + np.arange(15)[None, :] + np.arange(n)[:, None] * 0.1   # data: left half
    with tempfile.TemporaryDirectory() as d:
        tif = Path(d) / "dem.tif"
        with rasterio.open(tif, "w", driver="GTiff", height=n, width=n, count=1, dtype="float32",
                           crs=C.TARGET_CRS, transform=from_origin(x0, y0, res, res),
                           nodata=np.nan) as dst:
            dst.write(dem, 1)
        xl = lambda a, b: box(x0 + a * res, y0 - 20 * res, x0 + b * res, y0 - 5 * res)
        gdf = gpd.GeoDataFrame({"fid_1": [1, 2, 3]}, crs=C.TARGET_CRS, geometry=[
            xl(2, 10),                                            # 1: over data
            xl(20, 28),                                           # 2: over nodata (the bug)
            box(x0 + 1e5, y0 + 1e5, x0 + 1e5 + 50, y0 + 1e5 + 50)])   # 3: outside the DEM
        r, masked, xll, yll, rx, ry = MS.load_dem_from_tif(tif, gdf_clip=gdf, fid=1)
        assert MS.count_valid_dem_pixels(masked) > 0 and (rx, ry) == (res, res)
        assert masked.shape[0] > 0 and masked.shape[1] > 0
        for bad in (2, 3):
            try:
                MS.load_dem_from_tif(tif, gdf_clip=gdf, fid=bad)
            except ValueError as e:
                assert "zero-size" not in str(e), f"fid {bad}: unclear error {e}"
            except Exception as e:                 # noqa: BLE001  (rioxarray NoDataInBounds)
                assert "zero-size" not in str(e), f"fid {bad}: unclear error {e}"
            else:
                raise AssertionError(f"fid {bad}: empty clip must raise")
        try:
            MS.load_dem_from_tif(tif, gdf_clip=gdf, fid=2)
        except ValueError as e:
            assert "no valid" in str(e) and "fid_1=2" in str(e), e
    assert MS.count_valid_dem_pixels(np.array([[-9999.0, 1.0], [np.nan, 2.0]])) == 2, "nodata counted"


def test_bc_and_forcing_containers():
    import types
    import numpy as np
    import pipeline_forcing as F
    a = types.SimpleNamespace(outlet_flux=-1e-6, outlet_side=None, bottom_flux=0.0,
                              ic_mode="wt", ic_wtposition=2.5, ic_pressure_head=-10.0)
    bc = C.BCConfig.from_args(a)
    assert bc.ic_label == "WT depth 2.5 m (INDP=4)" and bc.bottom_label == "disabled (closed)"
    calls = []
    simu = types.SimpleNamespace(update_ic=lambda **k: calls.append(k))
    bc.apply_ic(simu)
    C.BCConfig(ic_mode="pressure", ic_pressure_head=-3.0).apply_ic(simu)
    assert calls == [dict(INDP=4, WTPOSITION=2.5), dict(INDP=0, pressure_head_ini=-3.0)], calls
    for bad in (dict(ic_mode="x"), dict(outlet_side="north"), dict(ic_wtposition=-1.0)):
        try:
            C.BCConfig(**bad)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)
    T, S = 3, 4
    kw = dict(t_atmbc=[0, 86400, 172800], valid_times=np.arange(T), n_surf=S)
    f = F.Forcing(ETp_nodes=np.ones((T, S)), rain_nodes=np.zeros((T, S)),
                  net_flux=-np.ones(T), **kw)
    assert f.is_etp and f.n_steps == T
    assert not F.Forcing(None, None, np.zeros(T), t_atmbc=kw["t_atmbc"],
                         valid_times=kw["valid_times"]).is_etp
    for bad in (dict(ETp_nodes=np.ones((T, S + 1)), rain_nodes=np.zeros((T, S)), net_flux=np.zeros(T)),
                dict(ETp_nodes=np.ones((T, S)), rain_nodes=None, net_flux=np.zeros(T)),
                dict(ETp_nodes=np.ones((T, S)), rain_nodes=np.zeros((T, S)), net_flux=np.zeros(T + 1))):
        try:
            F.Forcing(**bad, **kw)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)


def test_export_mesh_props(tmp_path=None):
    import os, tempfile, types, datetime as dtm
    import run_cathy_lai as A
    d = tempfile.mkdtemp(); old = os.getcwd(); os.chdir(d)
    try:
        vtk = os.path.join(d, "proj", "vtk"); os.makedirs(vtk)
        open(os.path.join(vtk, "proj.vtk"), "w").write("x")
        calls = []
        ok = types.SimpleNamespace(workdir=d, project_name="proj",
                                   map_soil_root_to_mesh=lambda: calls.append(1))
        A.export_mesh_props(ok, dtm.datetime(2020, 7, 1))
        assert calls == [1] and os.path.exists("mesh_props/proj_202007.vtk")
        A._MESH_PROPS_WARNED = False
        old_py = types.SimpleNamespace(workdir=d, project_name="proj")
        A.export_mesh_props(old_py, dtm.datetime(2020, 8, 1))   # must not raise
        assert A._MESH_PROPS_WARNED and not os.path.exists("mesh_props/proj_202008.vtk")
    finally:
        os.chdir(old)


def test_run_pipeline_split():
    import inspect
    import run_cathy_lai as A
    params = list(inspect.signature(A.run_monthly_loop).parameters)
    assert params == ["args", "inp", "ms", "atm", "ks_cfg", "ds_LAI_raster",
                      "first_iteration", "spinup_done", "ckpt"], params
    src = inspect.getsource(A.run_pipeline)
    assert [n for n in inspect.signature(A.configure_model).parameters] == ["args", "inp", "ms", "atm", "ckpt"]
    assert set(A.ModelSetup.__dataclass_fields__) == {"ds_LAI_raster", "outlet_node_id",
                                                      "first_iteration", "spinup_done"}
    assert "configure_model(" in src and "run_spinup(" not in src
    assert len(src.splitlines()) < 40, len(src.splitlines())
    assert "run_monthly_loop(" in src and "for dt, lai_2d in iter_monthly_lai" not in src
    assert "for dt, lai_2d in iter_monthly_lai" in inspect.getsource(A.run_monthly_loop)


def test_monthly_loop_helpers():
    import inspect, tempfile, types
    import numpy as np, pandas as pd
    from pathlib import Path
    import run_cathy_lai as A
    assert list(inspect.signature(A.refresh_mesh_mapping).parameters) == [
        "simu", "fm", "ds_etp", "ds_rain", "raster_DEM_masked",
        "n_surf", "ds_mesh", "ETp_nodes", "rain_nodes"]
    src = inspect.getsource(A.run_monthly_loop)
    for call in ("write_etp_forcing(", "save_run_figures("):
        assert call in src, call
    assert "refresh_mesh_mapping(" in inspect.getsource(A.run_one_month)
    assert "simu.create_mesh_vtk(" not in src and "plot_run_summary(" not in src
    # write_etp_forcing: no-op without ETp, writes a (datetime, node) file otherwise
    with tempfile.TemporaryDirectory() as d:
        fm = types.SimpleNamespace(use_etp=True, use_etp_ts=True)
        A.write_etp_forcing(types.SimpleNamespace(use_etp=False, use_etp_ts=False), None, None, Path(d))
        assert not (Path(d) / "etp_output.nc").exists()
        times = pd.date_range("2020-01-01", periods=3)
        A.write_etp_forcing(fm, np.ones((3, 4)) * 1e-8, times, Path(d))
        assert (Path(d) / "etp_output.nc").exists()
        # save_run_figures must never raise, even with empty stats
        A.save_run_figures([], types.SimpleNamespace(), "x", Path(d))
        # refresh_mesh_mapping: when n_surf already matches, inputs are returned untouched
        simu = types.SimpleNamespace(create_mesh_vtk=lambda verbose=True: None,
                                     read_outputs=lambda k: {"nnod": 4})
        e, r = np.zeros((3, 4)), np.ones((3, 4))
        g, n, dm, e2, r2 = A.refresh_mesh_mapping(simu, fm, None, None, None, 4, "dsm", e, r)
        assert n == 4 and dm == "dsm" and e2 is e and r2 is r and g["nnod"] == 4


def test_config_env_paths():
    import importlib, os
    import pipeline_config as C
    keys = ("AGRAMON_ROOT", "AGRAMON_PATH_ET", "AGRAMON_LAI_PATH", "AGRAMON_CODES")
    saved = {k: os.environ.pop(k, None) for k in keys}
    try:
        importlib.reload(C)
        default_et = C.PathET
        os.environ["AGRAMON_ROOT"] = "/data/nc"
        importlib.reload(C)
        assert str(C.PathET) == "/data/nc/GRwater/data/satellite/Agramon", C.PathET
        os.environ["AGRAMON_PATH_ET"] = "/data/et"
        importlib.reload(C)
        assert str(C.etp_path) == "/data/et/20161001_20241231_ET0.nc"
        assert str(C.rain_path).endswith("_TP.nc")
    finally:
        for k in keys:
            os.environ.pop(k, None)
            if saved[k] is not None:
                os.environ[k] = saved[k]
        importlib.reload(C)
    assert C.PathET == default_et


def test_run_one_month_split():
    import inspect
    import run_cathy_lai as A
    assert list(inspect.signature(A.run_one_month).parameters) == [
        "args", "inp", "ms", "atm", "st", "ks_cfg", "dt", "lai_2d",
        "spinup_done", "out_dir", "monthly_dir", "ckpt"]
    a = A.LoopState(True, 4, None, None, None, None)
    b = A.LoopState(False, 5, None, None, None, None)
    a.psi_records.append(1)
    assert b.psi_records == [] and a.active_zones_prev is None   # no shared mutable defaults
    loop = inspect.getsource(A.run_monthly_loop)
    assert "run_one_month(" in loop and "run_processor" not in loop
    assert "run_month(" in inspect.getsource(A.run_one_month)      # processor call goes through the backend (3.2)
    assert len(loop.splitlines()) < 150, len(loop.splitlines())


def test_agramon_cli_parses():
    """The CLI must build (guards against duplicate option strings, which only fail at parse time)."""
    import sys
    import run_cathy_lai as A
    old = sys.argv
    sys.argv = ["x", "--log-level", "DEBUG", "--log-to-file", "/tmp/x.log", "--log-file", "my.csv"]
    try:
        a = A._parse_args()
    finally:
        sys.argv = old
    assert a.log_file == "my.csv" and a.log_to_file == "/tmp/x.log" and a.log_level == "DEBUG"


def test_post_process():
    import os, tempfile
    import pandas as pd
    import run_post_process as PP
    d = tempfile.mkdtemp(); f = os.path.join(d, "log.csv")
    pd.DataFrame({"sim_index": [0, 1, 2, 3], "forcing_mode": [None, "etp_ts", "etp_ts", "etp"]}).to_csv(f, index=False)
    assert PP.list_logged_scenarios(f) == [0, 1, 2, 3]
    assert PP.list_logged_scenarios(f, "etp_ts") == [1, 2]
    assert PP.list_logged_scenarios(f, "etp") == [0, 3]          # legacy row without forcing_mode = etp
    pd.DataFrame({"sim_index": [5]}).to_csv(f, index=False)      # legacy log without the column
    assert PP.list_logged_scenarios(f, "etp") == [5] and PP.list_logged_scenarios(f, "era5") == []
    c = PP.build_commands(7, "l.csv", "prj", 5, monthly_ts=True, et_csv="e.csv", no_csv=True)
    assert c["results"][-1] == "--monthly-ts" and "--dem-res" in c["results"]
    assert c["et_compare"][-3:] == ["--et-csv", "e.csv", "--no-csv"] and "7" in c["et_compare"]
    assert PP.main(["--list", "--scenario", "3", "4"]) == 0
    # the run script exposes the flag and RunInputs carries the registry index
    import sys, run_cathy_lai as A
    old = sys.argv; sys.argv = ["x", "--post-plots", "--post-et-csv", "e.csv"]
    try:
        a = A._parse_args()
    finally:
        sys.argv = old
    assert a.post_plots and a.post_et_csv == "e.csv"
    assert A.RunInputs.__dataclass_fields__["sim_index"].default == -1


def test_forcing_providers():
    import numpy as np, pandas as pd, xarray as xr
    import pipeline_forcing as F
    T, S = 5, 7
    t_etp = pd.date_range("2020-01-01", periods=T + 1)          # one extra day on the ETp side
    t_rain = pd.date_range("2020-01-02", periods=T + 1)         # offset: common axis = 5 days
    rng = np.random.default_rng(0)
    etp_mm = rng.uniform(0, 6, (T + 1, S + 3)); rain_mm = rng.uniform(0, 20, (T + 1, S + 3))
    ds_e = xr.Dataset({"ET_0-gf": (("time", "node"), etp_mm)}, coords={"time": t_etp})
    ds_r = xr.Dataset({"TP-DD": (("time", "node"), rain_mm)}, coords={"time": t_rain})
    calls = []
    def fake_map(ds, ds_mesh, variables):                       # stands in for mesh_tools.map_grid_to_mesh
        calls.append(variables); return ds
    prov = F.EtpGridProvider(ds_e, ds_r, fake_map)
    assert isinstance(prov, F.ForcingProvider) and prov.name == "etp"
    f = prov.build(None, {"nnod": S})
    assert isinstance(f, F.Forcing) and f.n_surf == S and f.ETp_nodes.shape == (T, S)
    assert calls == [["ET_0-gf"], ["TP-DD"]]
    # equivalence with the original inline formulas
    common = np.intersect1d(t_rain, t_etp)
    e = etp_mm[np.isin(t_etp, common)][:, :S] * 1e-3 / 86400
    r = rain_mm[np.isin(t_rain, common)][:, :S] * 1e-3 / 86400
    assert np.allclose(f.ETp_nodes, e) and np.allclose(f.rain_nodes, r)
    assert np.allclose(f.net_flux, (r - e).mean(axis=1))
    assert list(f.t_atmbc) == [0, 86400, 2 * 86400, 3 * 86400, 4 * 86400] and len(f.valid_times) == T
    # ERA5 provider
    times = pd.date_range("2020-01-01", periods=4)
    daily = xr.Dataset({"pev": ("valid_time", [-1., -2, -3, -4]), "tp": ("valid_time", [0., 1, 0, 2])},
                       coords={"valid_time": times})
    e5 = F.Era5Provider("ds", "gdf", lambda ds, g: daily)
    f5 = e5.build()
    assert f5.ETp_nodes is None and f5.n_surf is None and not f5.is_etp
    assert np.allclose(f5.net_flux, [-1, -1, -3, -2]) and list(f5.t_atmbc) == [0, 86400, 172800, 259200]
    assert e5.daily_ts is daily
    try:
        F.ForcingProvider().build(None, None); raise AssertionError("abstract build must raise")
    except NotImplementedError:
        pass


def test_scf_from_lai():
    """SCF = 1 - exp(-k LAI), mean per class, catchment mean for classes without pixels."""
    import types
    import pipeline_lai as L
    from pipeline_config import scf_mode_key
    lai = np.array([[0.1, 0.2, 0.3], [0.7, np.nan, 0.9]])
    veg = np.array([[1, 1, 2], [5, 1, 5]])
    got = L.class_scf_from_lai(lai, veg, 0.5)
    f = lambda v: 1 - np.exp(-0.5 * np.asarray(v))
    assert np.isclose(got[0], f([0.1, 0.2]).mean()) and np.isclose(got[1], f(0.3))
    assert np.allclose(got[2:4], f([0.1, 0.2, 0.3, 0.7, 0.9]).mean())      # no pixels: catchment mean
    assert np.isclose(got[4], f([0.7, 0.9]).mean())
    outside = np.array([[True, False, True], [True, True, True]])
    assert np.isclose(L.class_scf_from_lai(lai, veg, 0.5, valid=outside)[0], f(0.1))
    # a uniform LAI gives the matching fixed SCF; the mode picks a float or one value per class
    simu = types.SimpleNamespace(DEM=np.array([[1.0, 1.0, 1.0], [1.0, 1.0, -9999.0]]))
    args = types.SimpleNamespace(scf=0.25, scf_mode="fixed", scf_lai_k=0.5, lai_thresholds=None)
    assert L.month_scf(args, simu, lai, veg) == 0.25
    args.scf_mode = "lai"
    per_class = L.month_scf(args, simu, np.full((2, 3), 0.3), np.full((2, 3), 2))
    assert len(per_class) == 5 and np.allclose(per_class, f(0.3))
    assert np.isclose(L.month_scf(args, simu, lai, veg)[4], f(0.7)), "cells outside the DEM are ignored"
    assert scf_mode_key() == scf_mode_key("fixed", 0.3) == "fixed" and scf_mode_key("lai", 0.5) == "lai_k0.5"


def test_scf_variable_backend():
    import tempfile
    import types
    import pandas as pd
    import pipeline_backend as B
    import pipeline_lai as L
    import runs_registry as REG
    b = B.get_backend("scf_variable")
    assert isinstance(b, B.ScfVariableBackend) and len(B.SCF_SRC_COMMIT) == 40
    # rain day: negative evaporation = net infiltration, not ET
    df = pd.DataFrame({"ACT. TRAN": [0.0, 1.0], "ACT. EVAP": [-8.0, 2.0], "ACT. ETRA": [-8.0, 3.0]})
    et = b.read_et(types.SimpleNamespace(read_outputs=lambda name: df))
    assert et["ACT. ETRA"].tolist() == [0.0, 3.0] and et["ACT. EVAP"].tolist() == [0.0, 2.0]
    try:
        b.read_et(types.SimpleNamespace(read_outputs=lambda name: df[["ACT. ETRA"]]))
    except RuntimeError:
        pass
    else:
        raise AssertionError("output of other sources must be refused")
    tmp = Path(tempfile.mkdtemp())
    src = tmp / "etran.f"
    keep = "               write(6,*)'DECREASE ZROOT, TOO CLOSE TO THE BOTTOM'\n               stop\n"
    src.write_text("         write(6,*) 'I=',I,' VEG_TYPE=',VEG_TYPE(I)\n         write(6,*) 'ZROOT=',ZROOT(1)\n"
                   + keep + "         write(6,*) 'I=',I,' OMG=',OMG(I),\n     &               ' PSI=',PSI(I)\n"
                   "         BTRAN(I) = 0\n")
    B.silence_etran(src)
    live = [ln for ln in src.read_text().splitlines(keepends=True) if not ln.startswith("C")]
    assert "".join(live) == keep + "         BTRAN(I) = 0\n"
    # balance error: mbeconv leaves out the root uptake (0.5 m3 over 100 s here)
    (tmp / "mbeconv").write_text("#INITIAL VOLUME OF WATER IN THE SUBSURFACE =   1.0E+02\n#h\n"
                                 "1 50. 0.3 0.3\n2 100. 0.6 0.6\n")
    (tmp / "fort.666").write_text("50.0 0.005\n100.0 0.005\n")
    assert np.isclose(B.mass_balance_error_pct(tmp / "mbeconv", tmp / "fort.666"), 0.1)
    # the soil file is checked: 3 header lines, 2 Feddes rows, 2 SCF
    (tmp / "p" / "input").mkdir(parents=True)
    (tmp / "p" / "input" / "soil").write_text("-150 PMIN\n0 IPEAT\n0.4 0.2 CBETA0\n0 1\n0 2\n2.5e-01\n5.0e-01\n0 IVGHU\n")
    simu = types.SimpleNamespace(workdir=str(tmp), project_name="p", input_dirname="input")
    L.check_soil_scf(simu, [0.25, 0.5])
    try:
        L.check_soil_scf(simu, [1.0, 1.0])
    except RuntimeError:
        pass
    else:
        raise AssertionError("a wrong SCF in the soil file must stop the run")
    # identity: sources and SCF mode change the hash, defaults keep the old one
    h = REG.param_hash
    assert h({"scf_mode": "fixed"}) == h({})
    assert len({h({}), h({"cathy_backend": "scf_variable"}),
                h({"cathy_backend": "scf_variable", "scf_mode": "lai_k0.5"}),
                h({"cathy_backend": "scf_variable", "scf_mode": "lai_k0.3"})}) == 4
    cfg = SR.parse_args("--dem-plot 3 --scf-mode lai --scf-lai-k 0.3 --cathy-backend scf_variable".split())
    c = SR.driver_command(cfg, SR.expand_runs(cfg)[0])
    assert c[c.index("--scf-mode") + 1] == "lai" and "--scf-lai-k=0.3" in c
    try:
        SR.parse_args(["--scf-mode", "lai"])
    except SystemExit:
        pass
    else:
        raise AssertionError("LAI-driven SCF needs the scf_variable sources")


def test_scf_maps():
    import tempfile
    from datetime import datetime as dt_
    import xarray as xr
    from pipeline_outputs import save_scf_maps
    tmp = Path(tempfile.mkdtemp())
    veg = {dt_(2020, 6, 1): np.array([[1, 2]]), dt_(2020, 7, 1): np.array([[2, 2]])}
    save_scf_maps([{"month": "2020-06"}], veg, tmp)
    assert not (tmp / "scf_output.nc").exists(), "fixed SCF: no map"
    save_scf_maps([{"month": "2020-06", "scf_class1": 0.1, "scf_class2": 0.2},
                   {"month": "2020-07", "scf_class1": 0.05, "scf_class2": 0.15}], veg, tmp)
    with xr.open_dataarray(tmp / "scf_output.nc") as da:
        assert np.allclose(da.values, [[[0.1, 0.2]], [[0.15, 0.15]]])


def test_cathy_backend():
    import types
    import tempfile
    import pipeline_backend as B
    b = B.get_backend()
    assert isinstance(b, B.ScfLaiBackend) and b.name == "scf_lai" and B.BACKENDS == ("scf_lai", "with_irr", "scf_variable")
    seen = {}
    simu = types.SimpleNamespace(run_processor=lambda **kw: seen.update(kw))
    b.run_month(simu, 1e-3, 100.0, 5.0)
    assert seen == {"IPRT1": 2, "DTMIN": 1e-3, "DTMAX": 100.0, "DELTAT": 5.0, "TRAFLAG": 0, "verbose": False}
    try:
        B.get_backend("nope"); raise AssertionError("nope")
    except ValueError:
        pass
    # with_irr: ATMBC = -ETp, rain in the irrigation file, lakes_map sized to the DEM
    w = B.get_backend("with_irr")
    got = {}
    prepro = Path(tempfile.mkdtemp())
    (prepro / "src").mkdir()
    (prepro / "src" / "mpar.f90").write_text("read DN_threshold\n")
    (prepro / "hap.in").write_text("ND = 1\nThreshold on the Strahler Stream Order = 0\nRivulet spacing =   2.000\n")
    simu = types.SimpleNamespace(
        DEM=np.array([[600.0, -9999.0]]), update_zone=lambda z: got.update(zone=z),
        hapin={"M": 32, "N": 9}, _prepro_path=lambda name: str(prepro / name),
        update_atmbc=lambda **kw: got.update(atmbc=kw),
        update_irrigation_map=lambda **kw: got.update(irr=kw),
        update_parm=lambda **kw: got.update(parm=kw),
        update_dem_parameters=lambda **kw: got.update(dem=kw),
        update_lakes_map=lambda a: got.update(lakes=a))
    rain, etp = np.array([0.0, 3.0]), np.array([2.0, 1.0])
    w.write_forcing(simu, [0, 86400], rain - etp, rain)
    assert np.allclose(got["atmbc"]["netValue"], -etp) and np.allclose(got["irr"]["rates"], rain)
    assert got["irr"]["irr_sw"] > 1 and got["irr"]["times"] == [0, 86400]
    w.prepare_layers(simu, 5.0, 5.0)
    assert got["dem"]["nstr"] == len(got["dem"]["zratio"]) == 15 and np.isclose(sum(got["dem"]["zratio"]), 1)
    w.prepare_mesh(simu)
    assert got["parm"]["ISIMGR"] == 2 and got["zone"].tolist() == [[1, 0]]
    assert (prepro / "hap.in").read_text() == "ND = 1\nRivulet spacing = 0.500\n"
    assert got["lakes"].shape == (32, 9) and not got["lakes"].any()
    try:
        w.write_forcing(simu, [0, 86400], rain - etp); raise AssertionError("rain is required")
    except ValueError:
        pass
    # the default backend keeps the net forcing; the backend is part of a run's identity
    b.write_forcing(simu, [0, 86400], rain - etp, rain)
    assert np.allclose(got["atmbc"]["netValue"], rain - etp)
    import runs_registry as REG
    assert REG.param_hash({"cathy_backend": "scf_lai"}) == REG.param_hash({})
    assert REG.param_hash({"cathy_backend": "with_irr"}) != REG.param_hash({})
    # mesh: rows without ivert have the flat base (1) and never match the uniform 3 m soil (0)
    assert REG.param_hash({"ivert": 1}) == REG.param_hash({}) != REG.param_hash({"ivert": 0})
    import sys, run_cathy_lai as A
    old = sys.argv; sys.argv = ["x", "--cathy-backend", "scf_lai"]
    try:
        assert A._parse_args().cathy_backend == "scf_lai"
    finally:
        sys.argv = old


def test_agramon_monthly_readers():
    import types, datetime as dtm
    import pandas as pd
    import pipeline_monthly as MR
    dt = dtm.datetime(2020, 7, 1)

    class Boom:
        def read_outputs(self, k):
            raise RuntimeError("no file")

    recs, stats = [], {}
    assert MR.read_sw_month(Boom(), dt, recs, stats, None) is None and not recs
    assert MR.read_recharge_month(Boom(), dt, recs, stats, None) is None
    assert MR.read_et_month(Boom(), dt, recs, stats, None, None, use_etp=False,
                            t_month=None, ETp_nodes=None, rain_nodes=None,
                            idx_month=None, eta_net_neg_mode="x") is None
    MR.read_hgraph_month(Boom(), dt, recs, None)           # must not raise
    assert not recs and not stats
    ok = types.SimpleNamespace(
        read_outputs=lambda k: pd.DataFrame({"time": [0.0, 86400.0], "Q": [1.0, 2.0]}))
    hg = []
    MR.read_hgraph_month(ok, dt, hg, None)
    assert len(hg) == 1 and "time_sec" in hg[0].columns


def test_agramon_monthly_psi_and_stats():
    import tempfile, types, datetime as dtm
    from pathlib import Path
    import pandas as pd
    import pipeline_monthly as MR
    dt = dtm.datetime(2020, 7, 1)

    class Log:
        def __init__(self): self.w, self.b = [], []
        def warn(self, m): self.w.append(m)
        def bullet(self, m): self.b.append(m)

    class Boom:
        def read_outputs(self, k): raise RuntimeError("no psi")

    log, recs, st = Log(), [], {"month": "2020-07"}
    df, status = MR.read_psi_month(Boom(), dt, recs, st, None, log, [86400.0])
    assert df is None and status.startswith("✗ PSI read failed") and log.w and not recs

    behind = types.SimpleNamespace(read_outputs=lambda k: pd.DataFrame(
        {0: [-1.0], 1: [-2.0]}, index=[100.0]))
    df, status = MR.read_psi_month(behind, dt, recs, st, None, log, [86400.0])
    assert df is None and status.startswith("⚠ not converged") and not recs

    nan = types.SimpleNamespace(read_outputs=lambda k: pd.DataFrame(
        {0: [-1.0, np.nan], 1: [-2.0, np.nan]}, index=[0.0, 86400.0]))
    assert MR.read_psi_month(nan, dt, [], {"month": "2020-07"}, None, log, [86400.0])[1].startswith("⚠ diverged")

    # a run with an unsolved month is not a finished run
    MR.check_all_months_solved([{"month": "2020-06", "solver_status": "✓ OK"}])
    try:
        MR.check_all_months_solved([{"month": "2020-06", "solver_status": "✓ OK"},
                                    {"month": "2020-07", "solver_status": status}])
    except RuntimeError as e:
        assert "1 of 2 months" in str(e) and "2020-07" in str(e)
    else:
        raise AssertionError("an unsolved month must fail the run")

    out = Path(tempfile.mkdtemp()); stats = []
    MR.report_month_stats(dt, {"month": "2020-07", "psi_mean": -1.5}, "✓ OK", log, stats, out)
    assert len(stats) == 1 and (out / "monthly_stats.csv").exists()
    assert stats[0]["solver_status"] == "✓ OK" and any("psi mean" in b for b in log.b)


def test_van_genuchten_options():
    """--vg-n, --vg-theta-r, --vg-psi-s: parsing, folder tag, run identity."""
    import contextlib, io
    import pipeline_config as C, runs_registry as REG, run_cathy_lai as A
    old = sys.argv
    try:
        for argv in (["--vg-n", "1"], ["--vg-theta-r", "1.2"], ["--vg-psi-s", "0"]):
            sys.argv = ["x", *argv]
            with contextlib.redirect_stderr(io.StringIO()):
                try:
                    A._parse_args()
                except SystemExit as e:
                    assert e.code == 2
                else:
                    raise AssertionError(f"{argv} must be refused")
        sys.argv = ["x"]
        a = A._parse_args()
        assert C.vg_tag(a) == "" and set(C.vg_params_from_args(a).values()) == {None}
        sys.argv = ["x", "--vg-n", "1.56", "--vg-theta-r", "0.078", "--vg-psi-s", "0.278"]
        a = A._parse_args()
        assert C.vg_tag(a) == "vg-n1.56-r0.078-psi0.278"
        assert C.vg_params_from_args(a) == {"vgncell": 1.56, "vgrmccell": 0.078, "vgpsatcell": 0.278}
    finally:
        sys.argv = old
    base = REG.param_hash({})
    assert REG.param_hash({"vg_n": None, "vg_psi_s": None}) == base
    assert len({base, REG.param_hash({"vg_n": 1.56}), REG.param_hash({"vg_theta_r": 0.078}),
                REG.param_hash({"vg_psi_s": 0.278})}) == 4


def test_root_depth_change():
    """--zroot-after / --zroot-change-date."""
    import types
    import pipeline_config as C
    import runs_registry as REG
    a = types.SimpleNamespace(zroot=2.0, zroot_factors=[0.5, 1, 1, 1, 1], zroot_after=None, zroot_change_date="2020-08-01")
    before = {1: 0.5, 2: 1, 3: 1, 4: 1, 5: 1}
    assert C.zroot_factors_from_args(a, "2021-01-01") == before and C.zroot_after_key(a) is None
    a.zroot_after = 0.8
    assert C.zroot_factors_from_args(a) == C.zroot_factors_from_args(a, "2020-07-31") == before
    after = C.zroot_factors_from_args(a, "2020-08-01")
    assert set(after) == set(before) and all(abs(v * a.zroot - 0.8) < 1e-12 for v in after.values())
    assert C.zroot_after_key(a) == "0.8@2020-08"
    assert REG.param_hash({}) == REG.param_hash({"zroot_after": None}) != REG.param_hash({"zroot_after": "0.8@2020-08"})


def test_scf_k_by_month():
    """--scf-lai-k-months / --scf-lai-k-months-after."""
    import types
    import pipeline_config as C
    import runs_registry as REG
    a = types.SimpleNamespace(scf_lai_k=2.0, scf_lai_k_months=None, scf_lai_k_months_after=None, zroot_change_date="2020-08-01")
    assert C.scf_k_at(a) == C.scf_k_at(a, "2021-01-01") == 2.0 and C.scf_k_months_key(a) is None
    a.scf_lai_k_months = [float(i) for i in range(1, 13)]
    assert C.scf_k_at(a) == 6.5 and C.scf_k_at(a, "2017-03-01") == 3 and C.scf_k_at(a, "2021-12-01") == 12
    key = C.scf_k_months_key(a)
    a.scf_lai_k_months_after = [0.5] * 12
    assert C.scf_k_at(a) == 6.5 and C.scf_k_at(a, "2020-07-01") == 7 and C.scf_k_at(a, "2020-08-01") == 0.5
    assert len({REG.param_hash({}), REG.param_hash({"scf_k_months": key}),
                REG.param_hash({"scf_k_months": C.scf_k_months_key(a)})}) == 3


def test_deep_water_options():
    """--bottom-head, --bottom-flux-postfire, --etp-dry-months."""
    import contextlib, io
    import xarray as xr
    import pipeline_config as C, pipeline_mesh as PM, runs_registry as REG, run_cathy_lai as A
    from pipeline_forcing import build_etp_ds_from_timeseries
    bc = C.BCConfig(bottom_flux=7e-9, bottom_flux_postfire=2e-9)
    assert bc.bottom_flux_at(None, "2020-07-01") == 7e-9, "spin-up uses the pre-fire flux"
    assert bc.bottom_flux_at("2020-06-15", "2020-07-01") == 7e-9
    assert bc.bottom_flux_at("2020-07-01", "2020-07-10") == 2e-9, "whole fire month is post-fire"
    assert C.BCConfig(bottom_flux=7e-9).bottom_flux_at("2021-01-01", "2020-07-01") == 7e-9
    assert C.BCConfig(bottom_head=0.0).bottom_label == "fixed pressure head 0 m"

    old = sys.argv
    try:
        for argv in (["--bottom-head", "0", "--bottom-flux", "1e-9"], ["--forcing", "etp", "--etp-dry-months", "1"],
                     ["--forcing", "etp_ts", "--etp-dry-months", "1"]):
            sys.argv = ["x", *argv]
            with contextlib.redirect_stderr(io.StringIO()):
                try:
                    A._parse_args()
                except SystemExit as e:
                    assert e.code == 2
                else:
                    raise AssertionError(f"{argv} must be refused")
        sys.argv = ["x", "--forcing", "etp_ts", "--etp-ts-column", "ET_0_wet", "--etp-dry-months", "12", "1", "1",
                    "--bottom-head=-1"]
        a = A._parse_args()
        assert a.etp_dry_months == [1, 12] and a.bottom_head == -1.0
    finally:
        sys.argv = old

    base = REG.param_hash({})
    assert REG.param_hash({"bottom_head": None, "etp_dry_months": None}) == base
    assert len({base, REG.param_hash({"bottom_head": 0.0}), REG.param_hash({"bottom_head": -1.0}),
                REG.param_hash({"bottom_flux_postfire": 0.0}), REG.param_hash({"etp_dry_months": "1,12"})}) == 5

    days = pd.date_range("2020-05-30", "2020-10-02")
    df = pd.DataFrame({"t": days, "source": "treatments", "feature_id": 2, "ET_0_wet": 4.0, "ET_0_dry": 1.0})
    ds_rain = xr.Dataset({"rain": (("time", "y", "x"), np.zeros((len(days), 1, 1)))}, coords={"time": days})
    etp = build_etp_ds_from_timeseries(df, ds_rain, plot_id=3, column="ET_0_wet", rain_var="rain",
                                       dry_months=[10, 5])["ET_0-gf"][:, 0, 0].to_series()
    assert (etp[etp.index.month.isin([5, 10])] == 1).all() and (etp["2020-06":"2020-09"] == 4).all()

    # the base head goes to every base node, and an outlet node on the base gets no flux as well
    calls = {}
    bounds = pd.DataFrame({"time": [0, 0, 0, 1], "bot_bound": [False, True, True, True], "id_node": [0, 5, 6, 5]})
    simu = types.SimpleNamespace(
        mesh_bound_cond_df=bounds, grid3d={"mesh3d_nodes": None}, create_mesh_bounds_df=lambda *a: None,
        get_outlet_side=lambda outlet_side=None: "left", get_outlet_node=lambda: 0,
        compute_nodal_face_areas=lambda s: {0: 1.0, 5: 1.0}, check_neumann_flux_vs_ks=lambda *a, **k: None,
        update_sfbc=lambda **k: None, update_nansfdirbc=lambda **k: calls.__setitem__("dir", k),
        update_nansfneubc=lambda **k: calls.__setitem__("neu", k))
    PM.configure_boundary_conditions(simu, [0, 1], outlet_flux=-1e-6, bottom_head=-1.0)
    assert list(calls["dir"]["nodes"]) == [5, 6] and calls["dir"]["pressure_head"] == -1.0
    assert list(calls["neu"]["nodes"]) == [0]
    PM.configure_boundary_conditions(simu, [0, 1], outlet_flux=0.0)
    assert calls["dir"]["no_flow"] and calls["neu"]["no_flow"]


def test_agramon_monthly_prep_helpers():
    import os, tempfile, datetime as dtm
    import numpy as np
    import pipeline_monthly as MR
    vt = np.array(["2020-06-30", "2020-07-01", "2020-07-02", "2020-08-01"], dtype="datetime64[D]")
    idx = MR.month_forcing_indices(vt, dtm.datetime(2020, 7, 1))
    assert list(idx) == [1, 2] and len(MR.month_forcing_indices(vt, dtm.datetime(2021, 1, 1))) == 0
    old = os.getcwd(); os.chdir(tempfile.mkdtemp())
    try:
        MR.plot_month_forcing(np.linspace(-1e-8, 0, 5), dtm.datetime(2020, 7, 1), True)
        assert os.path.exists("figures_ETp_temp/forcing_202007.png")
    finally:
        os.chdir(old)


def test_agramon_log():
    import contextlib, io, logging, tempfile
    from pathlib import Path
    import pipeline_log as L
    log = L.get_logger("agramon_test")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        L.setup_logging("INFO")
        log.info("  hello")
        log.warning("  Warning: x")
        log.debug("hidden")
    assert buf.getvalue() == "  hello\n  Warning: x\n", repr(buf.getvalue())   # same as print
    buf = io.StringIO()
    f = Path(tempfile.mkdtemp()) / "sub" / "run.log"
    with contextlib.redirect_stdout(buf):
        L.setup_logging("WARNING", str(f)); L.setup_logging("WARNING", str(f))  # idempotent
        log.info("quiet"); log.error("boom")
    assert buf.getvalue() == "boom\n" and "ERROR" in f.read_text() and "quiet" not in f.read_text()
    # idempotent: one handler for this file (pytest adds its own FileHandler, so filter by path)
    assert len([h for h in logging.getLogger("agramon").handlers
                if isinstance(h, logging.FileHandler) and h.baseFilename == str(f.resolve())]) == 1
    try:
        L.setup_logging("LOUD")
    except ValueError:
        pass
    else:
        raise AssertionError("bad level accepted")
    L.setup_logging("INFO")
    # no bare print() left in the converted modules except the 3 multi-arg debug dumps
    import ast
    for mod in ("pipeline_forcing", "pipeline_lai", "pipeline_mesh", "pipeline_monthly",
                "runs_log", "pipeline_spinup"):
        tree = ast.parse(open(Path(__file__).resolve().parents[1] / f"{mod}.py").read())
        assert not [n for n in ast.walk(tree) if isinstance(n, ast.Call)
                    and getattr(n.func, "id", "") == "print"], mod


def test_recovery_metrics():
    import numpy as np
    import pandas as pd
    import analysis_recovery as R
    idx = pd.date_range("2020-01-31", periods=12, freq="ME")
    ctrl = pd.Series(1.0, index=idx)
    burn = pd.Series([1.0] * 6 + [0.4, 0.5, 0.7, 0.92, 0.95, 1.0], index=idx)   # fire 2020-07
    r = R.relative_to_control(burn, ctrl)
    assert np.isclose(r.iloc[6], 0.4)
    # recovered (|r-1|<=0.1) from Oct 2020 for >=3 months -> 3 months after July
    assert R.recovery_time(r, "2020-07-01", tol=0.1, sustain=3) == 3.0
    assert np.isnan(R.recovery_time(r, "2020-07-01", tol=0.01, sustain=3))   # never within 1 %
    assert np.isnan(R.recovery_time(r, "2020-07-01", tol=0.1, sustain=4))    # run too short
    assert np.isclose(R.deficit(burn, ctrl, "2020-07-01"), 0.6 + 0.5 + 0.3 + 0.08 + 0.05)
    df_b = pd.DataFrame({"LAI": burn, "ETa": burn * 2}); df_c = pd.DataFrame({"LAI": ctrl, "ETa": ctrl * 2})
    tab = R.recovery_table(df_b, df_c, "2020-07-01")
    assert list(tab.index) == ["LAI", "ETa"] and np.isclose(tab.loc["LAI", "min_ratio"], 0.4)
    assert np.isclose(tab.loc["ETa", "deficit"], 2 * tab.loc["LAI", "deficit"])
    z = R.relative_to_control(burn, ctrl * 0)
    assert z.isna().all()
    for bad in (lambda: R.recovery_time(r, "2020-07-01", sustain=0),
                lambda: R.relative_to_control(burn.values, ctrl)):
        try:
            bad()
        except (ValueError, TypeError):
            pass
        else:
            raise AssertionError("bad input accepted")


def test_plot_hypotheses():
    import os, tempfile
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import plot_hypotheses as H
    d = tempfile.mkdtemp()
    # skill: perfect, biased, degenerate
    s = pd.Series(np.arange(10.0)); sk = H.skill_metrics(s, s)
    assert sk["rmse"] == 0 and all(np.isclose(sk[k], 1) for k in ("r", "nse", "kge")), sk
    sk = H.skill_metrics(s + 1, s)
    assert np.isclose(sk["bias"], 1) and np.isclose(sk["rmse"], 1) and sk["r"] > 0.999
    assert np.isnan(H.skill_metrics(pd.Series([1.0]), pd.Series([1.0]))["rmse"])
    assert np.isnan(H.skill_metrics(pd.Series([1.0, 1.0, 1.0]), pd.Series([1.0, 2.0, 3.0]))["r"])
    # run summary (+ missing columns tolerated, solver flag marker)
    st = pd.DataFrame({"month": ["2020-01", "2020-02", "2020-03"], "eta_mean": [1.0, 2.0, 1.5],
                       "psi_mean": [-3, -4, -5], "solver_status": ["✓ OK", "⚠ not converged (1 < 2)", "✓ OK"]})
    f = H.plot_run_summary(st, "2020-02-01", out=os.path.join(d, "rs.png"))
    assert os.path.getsize(os.path.join(d, "rs.png")) > 1000 and len(f.axes) == 2
    st["permx_mm_hr"] = [36.0, 20.0, 30.0]       # applied Ks -> extra log-scale panel on top
    f = H.plot_run_summary(st, "2020-02-01")
    assert len(f.axes) == 3 and f.axes[0].get_yscale() == "log" and f.axes[0].get_ylabel().startswith("Ks")
    for bad in (pd.DataFrame({"x": [1]}), pd.DataFrame({"month": ["2020-01"]})):
        try:
            H.plot_run_summary(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("bad stats accepted")
    # validation panel
    idx = pd.date_range("2020-01-01", periods=60, freq="D")
    obs = pd.Series(np.sin(np.arange(60) / 8) + 2, index=idx)
    f = H.plot_validation_panel(obs * 1.1 + 0.2, obs, out=os.path.join(d, "val.png"))
    assert len(f.axes) == 3
    try:
        H.plot_validation_panel(obs, obs.shift(1000).dropna())
    except ValueError:
        pass
    else:
        raise AssertionError("empty overlap accepted")
    # water balance
    mi = pd.date_range("2020-01-31", periods=6, freq="ME")
    wb = pd.DataFrame({"precip": [50, 40, 30, 10, 5, 0.0], "eta": [20, 25, 30, 20, 10, 5.0],
                       "recharge": [5, 5, 2, 0, 0, 0.0]}, index=mi)
    f = H.plot_water_balance(wb, out=os.path.join(d, "wb.png")); assert len(f.axes) == 1
    # recovery panels
    ic = pd.date_range("2020-01-31", periods=12, freq="ME")
    ctrl = pd.DataFrame({"LAI": 1.0, "ETa": 2.0}, index=ic)
    burn = ctrl * pd.Series([1.0] * 6 + [0.4, 0.5, 0.7, 0.92, 0.95, 1.0], index=ic).to_numpy()[:, None]
    f = H.plot_recovery_panels(burn, ctrl, "2020-07-01", out=os.path.join(d, "rec.png"))
    assert len(f.axes) == 4 and "recovered after 3 months" in f.axes[1].get_title()
    plt.close("all")


def test_check_monthly_sanity():
    import datetime as dtm
    import numpy as np
    import pandas as pd
    import pipeline_checks as C
    dt = dtm.datetime(2020, 7, 1)
    t = [0.0, 86400.0, 2 * 86400.0]; idx = np.array([0, 1, 2])
    n_surf = 2
    etp = np.full((3, n_surf), 5e-8); rain = np.full((3, n_surf), 1e-8)
    sw = pd.DataFrame({"sw": [0.2, 0.5, 1.2]})
    psi = pd.DataFrame({"psi": [-1.0, -50.0, -2000.0]})
    et = pd.DataFrame({"time_sec": [0.0, 0.0, 86400.0, 86400.0],
                       "SURFACE NODE": [1, 2, 1, 2],
                       "ACT. ETRA": [1e-8, 1e-8, 9e-8, 1e-8]})            # one value > ETp
    rec = pd.DataFrame({"time_sec": [0.0, 86400.0], "X": [0.0, 0.0], "rech": [1e-9, 1e-9]})
    st = {}
    w = C.check_monthly_sanity(dt, st, psi, sw, et, rec, t, idx, etp, rain)
    assert st["sw_out_of_bounds_n"] == 1 and st["psi_extreme_n"] == 1 and st["eta_exceeds_etp_n"] == 1
    assert len([x for x in w if "SW value" in x]) == 1 and any("exceed ETp" in x for x in w)
    # rain 3 d * 1e-8 m/s * 86400 * 1000 = 2.592 mm; ETa mean per output time; residual is rain - ETa - recharge
    assert np.isclose(st["rain_in_mm"], 3 * 1e-8 * 86400 * 1e3)
    assert np.isclose(st["eta_out_mm"], (1e-8 + 5e-8) * 86400 * 1e3)
    assert np.isclose(st["water_balance_residual_mm"],
                      st["rain_in_mm"] - st["eta_out_mm"] - st["recharge_out_mm"])
    # clean month: no warnings, no keys for missing inputs, never raises on junk
    st2 = {}
    ok = C.check_monthly_sanity(dt, st2, pd.DataFrame({"psi": [-1.0]}), pd.DataFrame({"sw": [0.5]}),
                                None, None, None, None, None, None)
    assert ok == [] and st2["sw_out_of_bounds_n"] == 0 and "rain_in_mm" not in st2
    bad_et = pd.DataFrame({"time_sec": [0.0], "SURFACE NODE": [99], "ACT. ETRA": [1.0]})
    C.check_monthly_sanity(dt, {}, None, None, bad_et, None, t, idx, etp, rain)   # must not raise
    # big residual -> water-balance warning
    st3 = {}
    w3 = C.check_monthly_sanity(dt, st3, None, None, et.assign(**{"ACT. ETRA": 0.0}), rec, t, idx,
                                etp, rain * 100, wb_residual_frac=0.5)
    assert any("water balance residual" in x for x in w3)


def test_plot_ks_scenarios():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import plot_ks_scenarios as K
    months = pd.date_range("2019-07-01", "2022-07-01", freq="MS")
    df = K.ks_trajectories(months, "2020-07-01", presets=["median", "lower_bound"])
    assert set(df["mode"]) == set(K.MODES) and set(df["preset"]) == {"median", "lower_bound"}
    pre = df[df["date"] < "2020-07-01"]
    assert np.allclose(pre["ratio"], 1.0)                              # unburned before the fire
    med = df[(df["preset"] == "median")]
    t0 = med[(med["date"] == "2020-07-01")].set_index("mode")["ks_mm_hr"]
    assert np.isclose(t0["time"], 12.9) and np.isclose(t0["burn_severity"], 19.5 * (1 - 0.5 * 0.8))
    late = med[(med["date"] == "2022-07-01")].set_index("mode")["ratio"]
    assert late["time"] > 0.99 and late["lai"] > 0.99 and np.isclose(late["burn_severity"], 0.6)
    try:
        K.ks_trajectories(months, "2020-07-01", severity=2)
    except ValueError:
        pass
    else:
        raise AssertionError("bad severity accepted")
    fig = K.plot_ks_scenarios(df, "2020-07-01")
    assert len(fig.axes) == 2
    plt.close("all")


def test_matching_control_by_unburned_ks():
    import sys, io, os, contextlib
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "synthetic_LAI_Ks"))
    import synthetic_ksfire_analysis as SA
    def run(mode, two, ks=None):
        meta = {"mode": mode, "two_layers": two}
        if ks is not None:
            meta["ks_unburned_mm_hr"] = ks
        return {"meta": meta}
    runs = {"control_2L": run("off", True, 43.8), "control_ks_lower_2L": run("off", True, 5.0),
            "control_1L": run("off", False, 43.8),
            "lai_2L": run("lai", True, 43.8), "time_lower_2L": run("time", True, 5.0),
            "time_old_2L": run("time", True), "lai_1L": run("lai", False, 43.8),
            "time_noctl_2L": run("time", True, 19.5)}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        c = SA.matching_control(runs)
    assert c["lai_2L"] == "control_2L" and c["time_lower_2L"] == "control_ks_lower_2L"
    assert c["lai_1L"] == "control_1L" and c["control_ks_lower_2L"] == "control_ks_lower_2L"
    assert c["time_old_2L"] == "control_2L"                      # old meta: layers-only fallback
    assert c["time_noctl_2L"] == "control_2L" and "WARNING" in buf.getvalue()


def test_cmp_eta_variants():
    import sys, tempfile
    from pathlib import Path
    import matplotlib
    matplotlib.use("Agg")
    import pandas as pd
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "synthetic_LAI_Ks"))
    import synthetic_ksfire_analysis as SA
    idx = pd.date_range("2020-01-01", periods=6, freq="MS")
    mon = pd.DataFrame({"etp_mm": 100.0, "eta_mm": 100.0, "eta_gross_mm": [60, 50, 40, 30, 30, 40.0],
                        "eta_raw_mm": [10.0] * 6}, index=idx)
    runs = {"a": {"mon": mon}, "b": {"mon": mon.drop(columns="eta_gross_mm")}}
    out = Path(tempfile.mkdtemp())
    SA.cmp_eta_variants(runs, {"a": {}, "b": {}}, "2020-03-01", out, 80)
    assert (out / "fig_cmp_eta_variants.png").stat().st_size > 1000
    try:
        SA.cmp_eta_variants({"b": runs["b"]}, {"b": {}}, None, out, 80)
    except ValueError:
        pass
    else:
        raise AssertionError("runs without eta_gross_mm accepted")
    assert SA.diagnose_eta_vs_etp({"a": {"mon": mon}}) == ["a"]


def test_synthetic_spinup():
    """Synthetic Ks/LAI study: spin-up on by default in scenario.py (3 x 2017, own
    root), cold-start checks override it, helpers pass their own smoke checks."""
    import sys, io, contextlib
    from pathlib import Path
    from datetime import date
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "synthetic_LAI_Ks"))
    import scenario as SC
    import synthetic_ksfire_LAI as SK
    sc = {s.name: s for s in SC.BUILTIN}
    a = SC._parse_args([])
    assert a.spinup_cycles == 3 and a.spinup_year == 2017
    root = Path("/tmp/r")
    cmd = SC.build_command(sc["lai_2L"], root, a)
    assert SK._parse_args(cmd[2:]).spinup_cycles == 3
    for name in ("deep_wt", "control_2L_nospinup", "lai_2L_nospinup"):
        assert SK._parse_args(SC.build_command(sc[name], root, a)[2:]).spinup_cycles == 0, name
        assert name in SC.EXCLUDE_FROM_COMPARISON
    a0 = SC._parse_args(["--no-spinup"])
    assert a0.spinup_cycles == 0 and "--spinup-cycles" not in SC.build_command(sc["lai_2L"], root, a0)
    for argv, suffix in (([], "synthetic_LAI_Ks_spinup"), (["--wet"], "synthetic_LAI_Ks_wet_spinup"),
                         (["--no-spinup"], "synthetic_LAI_Ks")):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            SC.main(argv + ["--dry-run", "--only", "control"])
        assert f"root: " in buf.getvalue() and f"/{suffix} |" in buf.getvalue(), (argv, buf.getvalue())
    with contextlib.redirect_stdout(io.StringIO()):
        SK._smoke_spinup(date(2020, 7, 1))
    extra = SC.load_config(Path(SC.HERE) / "scenarios.toml")     # the file the README documents
    assert {"sev_low_2L", "sev_high_2L", "lai_2L_wetIC"} <= {s.name for s in extra}
    for s in extra:
        SK._parse_args(SC.build_command(s, root, a)[2:])


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"  ok  {name}")
    print("smoke test OK")
