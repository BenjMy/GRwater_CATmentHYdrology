"""
pipeline_lai.py — LAI → vegetation class → soil/root-depth helpers
=================================================================
GRwater project — Agramon study site

Moved verbatim out of run_cathy_lai.py (REFACTORING.md, step 2.1).
"""

import argparse
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import binary_dilation, gaussian_filter, label as sp_label
from scipy.stats import mode

from pipeline_config import (LAI_THRESHOLDS, N_VEG_CLASSES, ZROOT_FACTORS,  # noqa: F401
                             check_lai_thresholds, lai_scenario_key, scf_label_for)
from pipeline_log import get_logger

log = get_logger(__name__)


def lai_to_veg_map(simu, lai_2d: np.ndarray,
                   thresholds=None) -> tuple[np.ndarray, dict[int, int]]:
    """
    Convert a 2-D LAI field to an integer vegetation-class map with
    *consecutive* classes starting at 1, as required by pyCATHY.

    Semantic classes, thresholds t1..t4 = ``thresholds`` (default
    ``pipeline_config.LAI_THRESHOLDS`` = 0.25 / 0.35 / 0.45 / 0.55, matched to
    the observed Agramon LAI range ~0.1 - 0.7 m2 m-2); upper-inclusive:
    ---------------------------------------------------------------------------
    1 : LAI <= t1            (very low / bare; burnt, post-fire)
    2 : t1 < LAI <= t2       (low / sparse)
    3 : t2 < LAI <= t3       (moderate)
    4 : t3 < LAI <= t4       (high / dense)
    5 : LAI > t4             (very high / very dense)

    Returns
    -------
    veg_remapped : (M, N) int array — consecutive classes 1 … K
    remap        : {original_semantic_class → remapped_class}
    """
    N = int(simu.hapin["N"])
    M = int(simu.hapin["M"])
    veg = np.ones((M, N), dtype=int)
    thr = check_lai_thresholds(LAI_THRESHOLDS if thresholds is None else thresholds)
    for i, thresh in enumerate(thr, start=2):
        veg[lai_2d > thresh] = i

    # NOTE: remap is intentionally the IDENTITY mapping over the fixed set of
    # semantic classes 1..N_VEG_CLASSES — NOT derived from np.unique(veg).
    # Re-deriving it per month (as before) renumbered whichever classes were
    # spatially present that month to consecutive 1..K, so the same veg-index
    # meant a different semantic class from one month to the next, and the
    # SOIL table size (and MAXVEG) mismatched whenever fewer than 5 classes
    # were present. Keeping it fixed means the soil table always has
    # N_VEG_CLASSES rows and row i always corresponds to semantic class i,
    # whether or not that class actually appears in the DEM this month.
    remap: dict[int, int] = {c: c for c in range(1, N_VEG_CLASSES + 1)}
    veg_remapped = veg  # already using the fixed semantic classes 1..N_VEG_CLASSES
    return veg_remapped, remap


def smooth_veg_map(
    veg: np.ndarray,
    min_patch_pixels: int = 4,
    n_classes: int | None = None,
) -> np.ndarray:
    """
    Remove isolated / salt-and-pepper pixels from a vegetation-class map
    using connected-component minimum-patch removal.
    """
    if n_classes is None:
        n_classes = int(veg.max())

    out = veg.copy()

    for cls in range(1, n_classes + 1):
        binary = out == cls
        labeled, n_features = sp_label(binary)

        for feat_id in range(1, n_features + 1):
            patch = labeled == feat_id
            if patch.sum() >= min_patch_pixels:
                continue

            border = binary_dilation(patch, iterations=1) & ~patch
            if not border.any():
                continue

            neighbour_vals = out[border]
            replacement = int(mode(neighbour_vals, keepdims=True).mode[0])
            out[patch] = replacement

    return out


def _apply_two_layer_ks(simu, df_spp, ks_top, ks_bottom, top_depth, permy_ratio, permz_ratio):
    """df_spp with PERMX/Y/Z set per CATHY layer (ks_top above top_depth, ks_bottom below)."""
    from pipeline_ks import layer_permx_profile, layers_from_simu
    zratio, base = layers_from_simu(simu)
    nstr = len(zratio)
    profile = layer_permx_profile(zratio, base, top_depth, ks_top, ks_bottom)
    if len(df_spp) == 1:
        df_spp = pd.concat([df_spp] * nstr, ignore_index=True)
        df_spp.index = pd.RangeIndex(1, nstr + 1)
    elif len(df_spp) != nstr:
        raise ValueError(f"two-layer Ks: SPP_map has {len(df_spp)} rows, expected 1 or "
                         f"NSTR={nstr} (one per CATHY layer)")
    for col, ratio in (("PERMX", 1.0), ("PERMY", permy_ratio), ("PERMZ", permz_ratio)):
        df_spp[col] = profile * ratio
    n_top = int((profile == ks_top).sum()) if ks_top != ks_bottom else 0
    label = (f"2 layers: PERMX={ks_top:.3e} (top {top_depth:g} m, {n_top}/{nstr} CATHY layers) / "
             f"{ks_bottom:.3e} m/s below; PERMY/PERMZ ratios {permy_ratio:g}/{permz_ratio:g}")
    return df_spp, label


def scf_from_lai(lai, k: float):
    """Vegetation cover fraction from LAI (Beer-Lambert): SCF = 1 - exp(-k LAI)."""
    return 1.0 - np.exp(-k * np.clip(lai, 0.0, None))


def class_scf_from_lai(lai_2d, veg_map, k: float, thresholds=None, valid=None) -> list[float]:
    """
    SCF of each vegetation class (1..N_VEG_CLASSES) for one month: mean of ``scf_from_lai`` over the
    pixels of the class (``valid``: optional mask of the catchment). A class without pixels gets the
    SCF of its central LAI, because CATHY averages the class map at the nodes and can produce
    classes that no pixel has.
    """
    thr = check_lai_thresholds(LAI_THRESHOLDS if thresholds is None else thresholds)
    edges = [0.0, *thr, 2 * thr[-1] - thr[-2]]
    lai_2d = np.asarray(lai_2d, dtype=float)
    ok = np.isfinite(lai_2d) if valid is None else np.isfinite(lai_2d) & valid
    out = []
    for c in range(1, N_VEG_CLASSES + 1):
        lai = lai_2d[ok & (np.asarray(veg_map) == c)]
        out.append(float(np.mean(scf_from_lai(lai, k))) if lai.size
                   else float(scf_from_lai((edges[c - 1] + edges[c]) / 2, k)))
    return out


def catchment_mask(simu) -> np.ndarray:
    """True for the DEM cells inside the catchment."""
    dem = np.asarray(simu.DEM, dtype=float)
    return np.isfinite(dem) & (dem != -9999)


def month_scf(args, simu, lai_2d, veg_map):
    """SCF of a month: ``--scf`` (a float), or one value per class with ``--scf-mode lai``."""
    if getattr(args, "scf_mode", "fixed") == "fixed":
        return args.scf
    return class_scf_from_lai(lai_2d, veg_map, args.scf_lai_k, getattr(args, "lai_thresholds", None),
                              valid=catchment_mask(simu))


def check_soil_scf(simu, expected) -> None:
    """Raise unless the soil file holds the ``expected`` SCF of every class (scf_variable sources:
    3 header lines, the Feddes rows, then one SCF per line)."""
    path = Path(simu.workdir) / simu.project_name / simu.input_dirname / "soil"
    n = len(expected)
    written = [float(ln) for ln in path.read_text().splitlines()[3 + n:3 + 2 * n]]
    if not np.allclose(written, expected, atol=1e-3):
        raise RuntimeError(f"{path}: SCF is {written}, expected {list(expected)}")


def update_soil_for_active_zones(
    simu,
    active_zones: set[int],
    remap: dict[int, int],
    base_zroot: float,
    pmin: float,
    scf: "float | list[float]",
    zroot_factors: dict[int, float] | None = None,
    permx: float | None = None,
    permy_ratio: float = 1.0,
    permz_ratio: float = 1.0,
    vgncell: float | None = None,
    vgrmccell: float | None = None,
    vgpsatcell: float | None = None,
    pcana: float | None = None,
    pcref: float | None = None,
    pcwlt: float | None = None,
    pz: float | None = None,
    omgc: float | None = None,
    feddes_crop: str | None = None,
    permx_bottom: float | None = None,
    ks_layer_depth: float | None = None,
) -> None:
    """
    ``zroot_factors`` overrides the module-level ZROOT_FACTORS mapping
    (semantic veg class 1-5 → root-depth multiplier) when given —
    normally built from ``--zroot-factors`` — falling back to
    ZROOT_FACTORS itself when None, so existing callers that don't pass
    it keep the original hardcoded behaviour.

    ``permx`` (m/s), when given — normally from ``--permx`` — overrides
    PERMX uniformly across every row of the SPP_map returned by
    ``simu.set_SOIL_defaults(SPP_map_default=True)``; PERMY/PERMZ follow
    via ``permy_ratio``/``permz_ratio`` (anisotropy). Left untouched
    (pyCATHY's own SPP default) when permx is None.

    ``scf`` is the root water uptake stress compensation factor, a float
    in [0, 1]: 1 = Feddes approach (ET ~ all transpiration), 0 =
    PMIN-threshold approach (sparse/arid cover), values in between blend
    the two. With the ``scf_variable`` sources it goes into the ``SCF`` column of
    the vegetation table and may be one value per class (``month_scf``); with the
    other sources it is a single value passed to ``simu.update_soil(SCF=scf)``.

    ``vgncell`` / ``vgrmccell`` / ``vgpsatcell``, when given, override the
    van Genuchten retention-curve columns (VGNCELL = n, VGRMCCELL =
    residual water content θr, VGPSATCELL = 1/alpha) uniformly across
    every row of df_spp, same broadcast pattern as permx above. Each is
    left at pyCATHY's own SPP default when None. Note VGRMCCELL must
    stay below POROS — simu.update_soil() itself warns (doesn't raise)
    if VGRMCCELL >= POROS for any row.

    ``pcana`` / ``pcref`` / ``pcwlt`` / ``pz`` / ``omgc``, when given,
    override the remaining Feddes (FP_map) columns — PCANA = anaerobiosis
    point h2, PCREF = field capacity h3, PCWLT = wilting point h4, PZ =
    empirical root-water-uptake exponent, OMGC = compensatory mechanism
    for root water uptake (0 < OMGC < 1) — uniformly across every row of
    df_fp, same broadcast pattern as the VG* overrides above. ZROOT (also
    part of FP_map) is handled separately by ``base_zroot``/``zroot_factors``,
    not here. Normally resolved once via ``feddes_params_from_args(args)``
    rather than being hardcoded at each call site — see that helper for how
    ``feddes_crop`` (pyCATHY's own literature lookup,
    ``pyCATHY.petro.Feddes_litterature``) feeds pcana/pcref/pcwlt when those
    are not explicitly overridden. ``feddes_crop`` itself is accepted here
    only for the run-log label below; the actual value resolution already
    happened in the caller.
    """
    inv_remap: dict[int, int] = {v: k for k, v in remap.items()}
    if zroot_factors is None:
        zroot_factors = ZROOT_FACTORS

    # Always build the SOIL vegetation table for the FULL fixed set of
    # N_VEG_CLASSES zones — matching MAXVEG — regardless of how many of
    # them are spatially present in the DEM this particular month. Zones
    # not currently active still get a physically-meaningful ZROOT (their
    # fixed zroot_factors value), they just aren't occupying any pixels
    # this month; they must not be dropped from the table, or the row
    # count stops matching MAXVEG and/or rows shift relative to the
    # semantic class each veg-index in the raster refers to.
    n_zones = N_VEG_CLASSES

    df_fp  = simu.set_SOIL_defaults(FP_map_default=True, nveg=n_zones)
    df_spp = simu.set_SOIL_defaults(SPP_map_default=True)

    template = df_fp.iloc[[0]]
    df_fp = pd.concat([template] * n_zones, ignore_index=True)
    # pd.concat(..., ignore_index=True) resets the index to a plain 0-based
    # RangeIndex(0, n_zones). But set_SOIL_defaults()/init_soil_FP_map_df()
    # index this table 1..n_zones ("Veg nb"), and cathy_tools.py's
    # _prepare_SOIL_vegetation_tb() reads it back with
    # FP_map[sfp].loc[iveg] for iveg in range(1, MAXVEG + 1) — so losing
    # the 1-based labels here means the last class (iveg == n_zones) is
    # never found, raising KeyError: n_zones. Re-attach the expected
    # labels; row order is already class 1..n_zones, so this is just
    # restoring the index, not reordering anything.
    df_fp.index = pd.RangeIndex(1, n_zones + 1)
    df_fp.index.name = "Veg nb"
    for key in df_fp.columns:
        if key == "ZROOT":
            df_fp[key] = [
                base_zroot * zroot_factors.get(inv_remap.get(z, z), 1.0)
                for z in range(1, n_zones + 1)
            ]

    permx_label = "pyCATHY default"
    if permx is not None:
        overrides = {
            "PERMX": permx,
            "PERMY": permx * permy_ratio,
            "PERMZ": permx * permz_ratio,
        }
        for col, val in overrides.items():
            if col in df_spp.columns:
                df_spp[col] = val
            else:
                log.warning(f"    WARNING: SPP_map has no '{col}' column — "
                      f"--permx/--permy-ratio/--permz-ratio ignored for it.")
        permx_label = (f"PERMX={permx:.3e}, PERMY={overrides['PERMY']:.3e}, "
                       f"PERMZ={overrides['PERMZ']:.3e} m/s")

        # Two-layer Ks (--permx-bottom / --ks-layer-depth): one SPP row per CATHY layer, the
        # top layer keeps the values set above, deeper layers get permx_bottom (same
        # anisotropy ratios). Rows are per layer, as in pyCATHY's SPP_map (NSTR rows, 1 zone).
        if permx_bottom is not None:
            df_spp, permx_label = _apply_two_layer_ks(
                simu, df_spp, permx, permx_bottom, ks_layer_depth, permy_ratio, permz_ratio)

    # Retention curve (van Genuchten) overrides — VGNCELL/VGRMCCELL/
    # VGPSATCELL — same broadcast-to-every-row pattern as permx above.
    vg_overrides = {
        "VGNCELL": vgncell,
        "VGRMCCELL": vgrmccell,
        "VGPSATCELL": vgpsatcell,
    }
    vg_label_parts = []
    for col, val in vg_overrides.items():
        if val is None:
            continue
        if col in df_spp.columns:
            df_spp[col] = val
            vg_label_parts.append(f"{col}={val:.4g}")
        else:
            log.warning(f"    WARNING: SPP_map has no '{col}' column — override ignored for it.")
    if (df_spp["VGRMCCELL"] >= df_spp["POROS"]).any():
        log.warning("    WARNING: VGRMCCELL >= POROS for at least one zone — "
              "residual water content exceeds porosity, fix before running.")
    vg_label = ", ".join(vg_label_parts) if vg_label_parts else "pyCATHY default"

    # Feddes (FP_map) overrides — PCANA/PCREF/PCWLT/PZ/OMGC — same
    # broadcast-to-every-row pattern as the VG* overrides above. ZROOT is
    # already handled per-zone by the loop earlier in this function.
    fp_overrides = {
        "PCANA": pcana,
        "PCREF": pcref,
        "PCWLT": pcwlt,
        "PZ": pz,
        "OMGC": omgc,
    }
    fp_label_parts = []
    for col, val in fp_overrides.items():
        if val is None:
            continue
        if col in df_fp.columns:
            df_fp[col] = val
            fp_label_parts.append(f"{col}={val:.4g}")
        else:
            log.warning(f"    WARNING: FP_map has no '{col}' column — override ignored for it.")
    if feddes_crop is not None:
        fp_label_parts.append(f"crop={feddes_crop} (literature)")
    fp_label = ", ".join(fp_label_parts) if fp_label_parts else "pyCATHY default"

    if "SCF" in df_fp.columns:          # scf_variable sources: one SCF per class
        df_fp["SCF"] = scf
        simu.update_soil(FP_map=df_fp, SPP_map=df_spp, PMIN=pmin)
        check_soil_scf(simu, df_fp["SCF"].tolist())
    elif np.ndim(scf):
        raise ValueError("one SCF per class needs --cathy-backend scf_variable")
    else:
        simu.update_soil(FP_map=df_fp, SPP_map=df_spp, PMIN=pmin, SCF=scf)
    semantic_active = sorted(inv_remap.get(z, z) for z in active_zones)
    scf_label = ("per class " + "/".join(f"{v:.3f}" for v in scf) if np.ndim(scf)
                 else scf_label_for(scf))
    log.info(f"    → Soil updated | table rows: {n_zones} (all zones, fixed) "
          f"| spatially active this month: {sorted(active_zones)} "
          f"(semantic: {semantic_active}) | PMIN: {pmin:g} m | SCF: {scf_label} | "
          f"Ks: {permx_label} | retention curve: {vg_label} | "
          f"Feddes: {fp_label}")


def iter_monthly_lai(lai_ds: xr.Dataset):
    """Yield the first (datetime, lai_2d) of each calendar month."""
    seen = set()
    for t in lai_ds["time"].values:
        dt  = pd.Timestamp(t).to_pydatetime()
        key = (dt.year, dt.month)
        if key in seen:
            continue
        seen.add(key)
        yield dt, lai_ds["LAI"].sel(time=t).values


# ── no-fire counterfactual LAI ──────────────────────────────────────────────
LAI_SCENARIOS = ("observed", "nofire")


def nofire_lai(lai_ds: xr.Dataset, fire_date: str, var: str = "LAI") -> xr.Dataset:
    """
    "Same hillslope, no fire" LAI: every month from ``fire_date`` on is replaced, pixel by pixel,
    by the mean of the same calendar month over the pre-fire record (climatology of all months
    before ``fire_date``). Months before the fire are unchanged, so a run with it differs from the
    observed run only after the fire. The spatial pattern and seasonality of the pre-fire canopy
    are kept; inter-annual variability after the fire is not (no LAI response to wet/dry years).
    """
    fire = pd.Timestamp(fire_date)
    times = pd.to_datetime(lai_ds["time"].values)
    pre = lai_ds[var].sel(time=times < fire)
    if pre.sizes["time"] == 0:
        raise ValueError(f"no LAI before the fire date {fire_date}: cannot build a no-fire series")
    clim = pre.groupby("time.month").mean("time", skipna=True)
    missing = sorted(set(range(1, 13)) - set(int(m) for m in clim["month"].values))
    if missing:
        raise ValueError(f"pre-fire LAI has no data for calendar month(s) {missing}")
    post = times >= fire
    out = lai_ds.copy(deep=True)
    if post.any():
        months = xr.DataArray(times[post].month, dims="time",
                              coords={"time": lai_ds["time"].values[post]})
        repl = clim.sel(month=months).drop_vars("month").transpose(*lai_ds[var].dims)
        out[var].loc[{"time": lai_ds["time"].values[post]}] = repl.values
    out[var].attrs = {**lai_ds[var].attrs,
                      "lai_scenario": "nofire",
                      "nofire_method": f"pre-fire monthly climatology (before {fire.date()}) "
                                       "repeated from the fire date on"}
    return out
