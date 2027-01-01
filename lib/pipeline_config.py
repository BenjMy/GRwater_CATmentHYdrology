"""
pipeline_config.py — Paths and constants for the Agramon pyCATHY pipeline
========================================================================
GRwater project — Agramon study site

Single place for everything that is a *setting* rather than logic:
machine-dependent data paths, CRS codes, the LAI → vegetation-class
scheme, SCF default, and the monthly sanity-check tolerances.

Nothing in here runs code with side effects beyond resolving paths.
"""

import argparse
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


# Column of the Agramon CSVs used as ETp (mm/day) in "etp_ts" mode: either
# "ET_0_wet" or "ET_0_dry" (selectable with --etp-ts-column).
ETP_TS_COLUMN_DEFAULT = "ET_0_dry"


# ── Data paths ────────────────────────────────────────────────────────────────
# ALL input paths are declared in lib/data_paths.toml (or the file named by the
# AGRAMON_DATA_CONFIG environment variable) so another catchment only needs its own
# TOML. Precedence, highest first:  AGRAMON_* env vars  >  TOML  >  built-in defaults:
#   AGRAMON_DATA_CONFIG  alternative TOML file          (default: lib/data_paths.toml)
#   AGRAMON_ROOT         data root, e.g. Nextcloud       (default: machine auto-detection)
#   AGRAMON_CODES        folder holding the repo         (default: ROOT/<general.codes>)
#   AGRAMON_LAI_PATH     LAI folder                      (default: ROOT/<vegetation.dir>)
#   AGRAMON_PATH_ET      folder with ETp/rain/ET/csv     (default: ROOT/<forcing.dir>)
#   AGRAMON_WB_PRJ_ROOT  CATHY project tree (post-proc)  (default: ROOT/<outputs.wb_prj_root>)
import os

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent

DATA_CONFIG_ENV = "AGRAMON_DATA_CONFIG"
DEFAULT_DATA_CONFIG = HERE / "data_paths.toml"


def _env_path(name, default):
    """Path from environment variable ``name`` (``~`` expanded), else ``default``."""
    val = os.environ.get(name, "").strip()
    return Path(val).expanduser() if val else Path(default)


def _read_toml(path: Path) -> dict:
    try:
        import tomllib                                    # Python >= 3.11
    except ModuleNotFoundError:
        try:
            import tomli as tomllib                       # type: ignore  (pip install tomli)
        except ModuleNotFoundError:
            raise SystemExit(f"Python < 3.11 needs the 'tomli' package to read {path}: "
                             "pip install tomli")
    return tomllib.loads(Path(path).read_text())


def _resolve(value, base: Path) -> Path:
    """'~' expanded; absolute kept; relative resolved against ``base``."""
    p = Path(str(value)).expanduser()
    return p if p.is_absolute() else Path(base) / p


# Built-in defaults == the previous hard-coded values (used when the TOML omits a key).
_DEFAULTS = {
    "general": {"root": "", "codes": "BenCSIC/Codes/Tech4agro_org"},
    "crs": {"target": "EPSG:25830", "native": "EPSG:32630"},
    "forcing": {"dir": "GRwater/data/satellite/Agramon",
                "etp_raster": "20161001_20241231_ET0.nc",
                "rain_raster": "20161001_20241231_TP.nc",
                "eo_et": "20161001_20241231_ET.nc",
                "etp_csv": "agramon_treatments_ET.csv",
                "et_csv": "agramon_ET.csv"},
    "vegetation": {"dir": ("BenCSIC/Training_Supervision/Supervision/"
                           "Xela_Carracedo_Practicas_2026_data/301a-biophysical/agramon/input"),
                   "file": "lai_monthly.nc"},
    "terrain": {"dem_tif": "DTMplots/20250618_AGRAMON100m_micasense_dtm.tif",
                "shapefile_dir": "data/microcuencas_13",
                "shapefile_names": ["microcuencas_13"],
                "control_shapefile_dir": "data/control_catchments_nofire",
                "control_shapefile_names": ["Control_catchments"]},
    "outputs": {"wb_prj_root": ("BenCSIC/Training_Supervision/Supervision/"
                                "Xela_Carracedo_Practicas_2026_data/SSHydro_withETp_withLAI")},
}


def load_data_config(path=None) -> dict:
    """The data-paths TOML merged over the built-in defaults (``path`` > $AGRAMON_DATA_CONFIG >
    lib/data_paths.toml > defaults only). Returns ``{section: {key: value}}``."""
    cfg = {sec: dict(vals) for sec, vals in _DEFAULTS.items()}
    chosen = Path(path).expanduser() if path else _env_path(DATA_CONFIG_ENV, DEFAULT_DATA_CONFIG)
    if chosen.exists():
        for sec, vals in _read_toml(chosen).items():
            if sec in cfg and isinstance(vals, dict):
                cfg[sec].update({k: v for k, v in vals.items() if v not in ("", None)})
    elif path or os.environ.get(DATA_CONFIG_ENV, "").strip():
        raise FileNotFoundError(f"data config not found: {chosen}")
    cfg["_source"] = {"file": str(chosen) if chosen.exists() else "built-in defaults"}
    return cfg


DATA_CFG = load_data_config()

HOME = Path.home()
if HOME.name == "z0272571a@campus.csic.es":
    _DEFAULT_ROOT = HOME / "Nextcloud"
else:
    _DEFAULT_ROOT = Path("/home/ben/Nextcloud")
ROOT = _env_path("AGRAMON_ROOT", _resolve(DATA_CFG["general"]["root"], Path.cwd())
                 if DATA_CFG["general"]["root"] else _DEFAULT_ROOT)

CODES = _env_path("AGRAMON_CODES", _resolve(DATA_CFG["general"]["codes"], ROOT))

# Repo root: CODES/GRwater_CATmentHYdrology when the repo lives there (historical layout),
# otherwise the checkout this file sits in, so a fresh clone works anywhere.
_repo_in_codes = (CODES / "GRwater_CATmentHYdrology")
EO_PATH = (_repo_in_codes if _repo_in_codes.exists() else REPO_ROOT).resolve()

LAI_PATH = _env_path("AGRAMON_LAI_PATH",
                     _resolve(DATA_CFG["vegetation"]["dir"], ROOT)).resolve()
LAI_FILE = LAI_PATH / DATA_CFG["vegetation"]["file"]

PathET        = _env_path("AGRAMON_PATH_ET", _resolve(DATA_CFG["forcing"]["dir"], ROOT))
etp_path      = PathET / DATA_CFG["forcing"]["etp_raster"]
rain_path     = PathET / DATA_CFG["forcing"]["rain_raster"]
EO_ET_PATH    = PathET / DATA_CFG["forcing"]["eo_et"]          # EO-EB ETa (validation reference)
ETP_CSV_NAME  = DATA_CFG["forcing"]["etp_csv"]                 # ETp time series (etp_ts forcing)
ET_CSV_NAME   = DATA_CFG["forcing"]["et_csv"]
ETP_CSV_PATH  = PathET / ETP_CSV_NAME

DEM_TIF         = _resolve(DATA_CFG["terrain"]["dem_tif"], EO_PATH)
SHAPEFILE_DIR   = _resolve(DATA_CFG["terrain"]["shapefile_dir"], EO_PATH)
SHAPEFILE_NAMES = list(DATA_CFG["terrain"]["shapefile_names"])
# Unburned (no-fire) control catchments, SHG river sub-basins (EPSG:25830, `Cod_Uni` id,
# `Tratmnt` = 0). The micro-catchments above are ALL burned: their "Control" treatment means
# burned but untreated. Not yet wired into the driver (needs a DEM and LAI covering them).
CONTROL_SHAPEFILE_DIR   = _resolve(DATA_CFG["terrain"]["control_shapefile_dir"], EO_PATH)
CONTROL_SHAPEFILE_NAMES = list(DATA_CFG["terrain"]["control_shapefile_names"])

WB_PRJ_ROOT = _env_path("AGRAMON_WB_PRJ_ROOT",
                        _resolve(DATA_CFG["outputs"]["wb_prj_root"], ROOT)).expanduser()


# ── Constants ─────────────────────────────────────────────────────────────────

# All spatial datasets are reprojected to this CRS before any operation.
# DEM / shapefiles : EPSG:25830 (UTM zone 30N, ETRS89)
# LAI / ETp / rain : EPSG:32630 (UTM zone 30N, WGS84) — same zone, different datum
TARGET_CRS = DATA_CFG["crs"]["target"]
NATIVE_CRS = DATA_CFG["crs"]["native"]

# LAI class boundaries  [very low | low | moderate | high | very high]
# Fixed values matched to the observed Agramon Sentinel-2 LAI (lai_monthly.nc,
# m2 m-2): 5-95 % range 0.10-0.70 over 2015-2025, yearly median ~0.40 before
# the fire and ~0.16-0.24 after it. Fixed (not data-quantile) boundaries keep a
# class physically identical between catchments (burned vs control) and
# through time. Override per run with --lai-thresholds, or per site with
# `lai_thresholds` in the [vegetation] section of data_paths.toml.
# 🐞 The previous default [1.0, 1.5, 2.0, 2.5] (written for a ~1-3 LAI range)
# put every Agramon cell in class 1 for every month, so LAI never changed
# ZROOT / Feddes. Runs logged without an `lai_thresholds` column used it
# (LEGACY_LAI_THRESHOLDS); the skip-if-done check never reuses them.
LEGACY_LAI_THRESHOLDS = [1.0, 1.5, 2.0, 2.5]
LAI_THRESHOLDS_DEFAULT = [0.25, 0.35, 0.45, 0.55]


def check_lai_thresholds(values) -> list:
    """Return ``values`` as floats; raise ValueError unless 4 strictly increasing numbers."""
    vals = [float(v) for v in values]
    if len(vals) != 4 or any(b <= a for a, b in zip(vals, vals[1:])):
        raise ValueError(f"LAI thresholds must be 4 strictly increasing values, got {values}")
    return vals


LAI_THRESHOLDS = check_lai_thresholds(
    DATA_CFG.get("vegetation", {}).get("lai_thresholds", LAI_THRESHOLDS_DEFAULT))


def lai_scenario_key(scenario: str, fire_date: str) -> str:
    """Run-log text of the LAI scenario (--lai-scenario): 'observed' or 'nofire@2020-07-01'."""
    if scenario == "observed":
        return "observed"
    import pandas as pd
    return f"{scenario}@{pd.Timestamp(fire_date).date()}"


def lai_thresholds_key(values) -> str:
    """Text of the thresholds as logged in the run CSV ("0.25,0.35,0.45,0.55")."""
    return ",".join(f"{float(v):g}" for v in values)

# Fixed number of semantic vegetation classes (very low / low / moderate /
# high / very high; the CLI calls them bare / sparse / moderate / dense / very
# dense). This must stay constant for the whole run and match MAXVEG passed
# to simu.update_cathyH(), since pyCATHY's SOIL vegetation table has a fixed
# row count for the whole project — it is NOT allowed to vary month to month
# with however many classes happen to be spatially present.
N_VEG_CLASSES = len(LAI_THRESHOLDS) + 1  # = 5

# Vegetation zone → root-depth multiplier
ZROOT_FACTORS = {
    1: 0.05,   # very low LAI  (LAI <= t1; burnt / post-fire)
    2: 0.25,   # low           (t1 < LAI <= t2)
    3: 1.0,    # moderate      (t2 < LAI <= t3)
    4: 1.5,    # high          (t3 < LAI <= t4)
    5: 2.0,    # very high     (LAI > t4)   t1..t4 = LAI_THRESHOLDS
}


# CF (root water uptake stress compensation factor) ──────────────────────
# SCF is a float in [0, 1] blending pyCATHY's two ET-partitioning approaches:
#   SCF = 1  Feddes approach — assumes ET is essentially all transpiration.
#            Reasonable when vegetation cover is dense/continuous.
#   SCF = 0  PMIN-threshold approach — appropriate for sparse-cover, arid
#            ecosystems where bare soil evaporation is a major part of ET
#            (also depends on spatial resolution).
#   0 < SCF < 1  intermediate blend of the two.
# Set explicitly via --scf. No automatic inference from PMIN or anything
# else — SCF is just a plain CLI parameter like ZROOT/PMIN.
SCF_DEFAULT = 1.0


def scf_type(raw: str) -> float:
    """argparse type= for --scf: a float, restricted to [0, 1]."""
    val = float(raw)
    if not (0.0 <= val <= 1.0):
        raise argparse.ArgumentTypeError(
            f"--scf must be between 0 and 1 (got {raw})"
        )
    return val


# --scf-mode: "fixed" = --scf everywhere; "lai" = SCF = 1 - exp(-k LAI), recalculated each month
SCF_MODES = ("fixed", "lai")
SCF_LAI_K_DEFAULT = 0.5       # CATHY_SCF_LAI README: k ~ 0.3-0.5 for clumped arid shrubs


def scf_mode_key(mode: str = "fixed", k: float = SCF_LAI_K_DEFAULT) -> str:
    """Run-identity string: 'fixed' or e.g. 'lai_k0.5'."""
    return "fixed" if (mode or "fixed") == "fixed" else f"lai_k{float(k):g}"


def scf_label_for(scf: float) -> str:
    """Human-readable label for a given SCF value, used in console/markdown
    logs. SCF=0/1 are named after pyCATHY's two approaches; anything in
    between is reported as a blend of the two."""
    if scf == 1.0:
        return f"{scf:g} (Feddes)"
    if scf == 0.0:
        return f"{scf:g} (PMIN-threshold)"
    return f"{scf:g} (blend of PMIN-threshold/Feddes)"


# ── Sanity-check thresholds (monthly loop) ─────────────────────────────────
# Tolerances for the physical-bounds and water-balance checks run after
# every month (see `check_monthly_sanity`). Not physical hard limits —
# just flags for "this deserves a look", so kept generous on purpose.
SW_TOL           = 0.01     # SW allowed slightly outside [0, 1] before flagging
PSI_SANITY_MIN   = -50.0    # m — PSI below this is flagged as extreme drying
ETA_TOL          = 1e-8     # m/s — ETa allowed slightly above ETp before flagging
WB_RESIDUAL_FRAC = 0.5      # flag if |water balance residual| > this fraction of rain_in


def scf_k_at(args: argparse.Namespace, dt=None) -> float:
    """k of SCF = 1 - exp(-k LAI) for the month ``dt``.

    ``--scf-lai-k`` all year, or the calendar-month value of ``--scf-lai-k-months``, replaced by
    ``--scf-lai-k-months-after`` from the month of ``--zroot-change-date`` on. Without ``dt`` (spin-up,
    one SCF for the whole year) the mean of the 12 values before the change.
    """
    k12 = getattr(args, "scf_lai_k_months", None)
    if not k12:
        return args.scf_lai_k
    if dt is None:
        return sum(k12) / 12
    import pandas as pd
    after = getattr(args, "scf_lai_k_months_after", None)
    if after and pd.Timestamp(dt).to_period("M") >= pd.Timestamp(args.zroot_change_date).to_period("M"):
        k12 = after
    return k12[pd.Timestamp(dt).month - 1]


def scf_k_months_key(args: argparse.Namespace) -> str | None:
    """Run-identity string of k by month; None when unused."""
    k12, after = getattr(args, "scf_lai_k_months", None), getattr(args, "scf_lai_k_months_after", None)
    if not k12:
        return None
    text = ",".join(f"{v:g}" for v in k12)
    if after:
        import pandas as pd
        text += "|" + ",".join(f"{v:g}" for v in after) + f"@{pd.Timestamp(args.zroot_change_date):%Y-%m}"
    return text


def zroot_factors_from_args(args: argparse.Namespace, dt=None) -> dict[int, float]:
    """
    Build the semantic-zone → root-depth-multiplier mapping consumed by
    ``update_soil_for_active_zones`` from ``--zroot-factors`` (5 values,
    positional order: bare, sparse, moderate, dense, very dense —
    matching ``ZROOT_FACTORS``' key order 1-5). Centralised here so the
    spin-up and main-loop call sites build the exact same mapping from
    the exact same CLI values instead of risking drift between the two.

    From the month of ``--zroot-change-date`` on, ``--zroot-after`` (m) replaces the root depth of every
    class. Without ``dt`` (spin-up) the depths before the change are returned.
    """
    after = getattr(args, "zroot_after", None)
    if after is not None and dt is not None:
        import pandas as pd
        if pd.Timestamp(dt).to_period("M") >= pd.Timestamp(args.zroot_change_date).to_period("M"):
            return {i + 1: after / args.zroot for i in range(len(args.zroot_factors))}
    return {i + 1: v for i, v in enumerate(args.zroot_factors)}


def zroot_after_key(args: argparse.Namespace) -> str | None:
    """Run-identity string of the root depth change, e.g. '0.8@2020-08'; None when unused."""
    if getattr(args, "zroot_after", None) is None:
        return None
    import pandas as pd
    return f"{args.zroot_after:g}@{pd.Timestamp(args.zroot_change_date):%Y-%m}"


def feddes_params_from_args(args: argparse.Namespace) -> dict[str, float | None]:
    """
    Resolve PCANA/PCREF/PCWLT/PZ/OMGC (the 5 non-ZROOT Feddes parameters —
    ZROOT is handled separately via --zroot/--zroot-factors) from CLI args,
    consumed by ``update_soil_for_active_zones``.

    When ``--feddes-crop`` is given, ``pyCATHY.petro.Feddes_litterature()``
    is used to look up literature PCANA/PCREF/PCWLT values for that crop
    (pyCATHY's own "cathy tool" for inferring Feddes parameters — see
    https://benjmy.github.io/pycathy_wrapper/content/SSHydro/plot_2_pyCATHY_inputs.html
    for the underlying FP_map convention) as the base value for those three
    columns instead of pyCATHY's hardcoded FP_map_default. --pz/--omgc have
    no literature equivalent in Feddes_litterature() and always fall back
    to pyCATHY's own default when unset.

    An explicit --pcana/--pcref/--pcwlt always wins over the literature
    lookup, matching how every other override in this script (--permx,
    --vgncell, etc.) lets an explicit CLI value take precedence over
    whatever baseline it would otherwise fall back to. Centralised here so
    the spin-up and main-loop call sites resolve the exact same values from
    the exact same CLI inputs instead of risking drift between the two.
    """
    lit_pcana = lit_pcref = lit_pcwlt = None
    lit_ref = None
    if args.feddes_crop is not None:
        from pyCATHY.petro import Feddes_litterature   # lazy: keeps this module importable without pyCATHY
        lit = Feddes_litterature(crop=args.feddes_crop)
        lit_pcana = float(lit["PCANA"])
        lit_pcref = float(lit["PCREF"])
        lit_pcwlt = float(lit["PCWLT"])
        lit_ref = lit.get("ref")

    return {
        "pcana": args.pcana if args.pcana is not None else lit_pcana,
        "pcref": args.pcref if args.pcref is not None else lit_pcref,
        "pcwlt": args.pcwlt if args.pcwlt is not None else lit_pcwlt,
        "pz": args.pz,
        "omgc": args.omgc,
        "feddes_crop": args.feddes_crop,
        "feddes_crop_ref": lit_ref,
    }


def vg_params_from_args(args: argparse.Namespace) -> dict[str, float | None]:
    """Van Genuchten overrides (--vg-n / --vg-theta-r / --vg-psi-s) as ``update_soil_for_active_zones``
    takes them; None keeps pyCATHY's own value."""
    return {"vgncell": getattr(args, "vg_n", None),
            "vgrmccell": getattr(args, "vg_theta_r", None),
            "vgpsatcell": getattr(args, "vg_psi_s", None)}


def vg_tag(args: argparse.Namespace) -> str:
    """Run-folder tag of the van Genuchten overrides, e.g. 'vg-n1.56-r0.078-psi0.278' ('' when unused)."""
    parts = [f"{k}{v:g}" for k, v in zip(("n", "r", "psi"), vg_params_from_args(args).values())
             if v is not None]
    return "-".join(["vg", *parts]) if parts else ""


# ── Forcing mode (replaces the former module globals, REFACTORING.md 2.13) ─────
#   "era5"   -> ERA5 point series (deprecated, quick-test only)
#   "etp"    -> satellite ETp raster + satellite rain raster (PathET files)
#   "etp_ts" -> ETp from the Agramon ET CSV time series (uniform over all pixels,
#               treatment selected by --dem-plot) + satellite rain raster
FORCING_MODE_DEFAULT = "etp_ts"

# 'ACT. ETRA_patched' on days with ETp > rain (see apply_eta_artefact_floor):
# "gross" = min(ETp, ACT. ETRA + rain), "etp" = ETp (hides soil-limited days), "off" = ACT. ETRA.
ETA_NET_NEG_MODE_DEFAULT = "gross"

FORCING_LABELS = {
    "era5": "ERA5",
    "etp": "satellite ETp + rain",
    "etp_ts": "ETp time series (CSV) + satellite rain",
}


@dataclass(frozen=True)
class ForcingMode:
    """Immutable forcing choice of one run (``--forcing``), carried in ``RunInputs``.

    "etp" and "etp_ts" share the whole per-node ETp/rain machinery (they differ only in
    how ``ds_etp`` is built), hence ``use_etp`` is True for both.
    """
    name: str

    def __post_init__(self):
        if self.name not in FORCING_LABELS:
            raise ValueError(f"forcing must be one of {list(FORCING_LABELS)}, got {self.name!r}")

    @classmethod
    def from_name(cls, name: str, warn: bool = True) -> "ForcingMode":
        fm = cls(name)
        if warn and name == "era5":
            warnings.warn(
                "--forcing era5 is deprecated (quick-test only) and will be removed; "
                "use 'etp' or 'etp_ts' (see REFACTORING.md, step 3.3).",
                DeprecationWarning, stacklevel=2)
        return fm

    @property
    def label(self) -> str:
        return FORCING_LABELS[self.name]

    @property
    def use_etp(self) -> bool:
        return self.name in ("etp", "etp_ts")

    @property
    def use_etp_ts(self) -> bool:
        return self.name == "etp_ts"



# ─────────────────────────────────────────────────────────────
# Mesh geometry
# ─────────────────────────────────────────────────────────────
# CATHY's IVERT: 0 = base parallel to the surface, so the soil is ``base`` (3 m) thick everywhere;
# 1 = flat base ``base`` below the lowest surface point, i.e. 3 to 66 m of soil on Agramon plot 3.
# Runs logged before the ``ivert`` column existed used 1.
MESH_IVERT = 0
LEGACY_MESH_IVERT = 1


# ─────────────────────────────────────────────────────────────
# Boundary / initial conditions (REFACTORING.md 2.9)
# ─────────────────────────────────────────────────────────────
@dataclass(frozen=True)
class BCConfig:
    """
    Boundary and initial conditions of one run (replaces seven loose
    ``args.*`` reads).

    Units: fluxes in m/s, negative = water leaving the domain (Neumann);
    ``ic_wtposition`` is the water-table depth below the surface (m, >= 0; INDP=4, since INDP=3
    measures a height above the base of the soil). It may lie below the base of the mesh;
    ``ic_pressure_head`` is a uniform pressure head (m, negative = unsaturated).
    ``outlet_side`` is None for auto-detection from the DEM.
    ``bottom_head`` is a pressure head (m) held at every base node (Dirichlet): 0 = water table at
    the base, -1 = water table 1 m below it, None = no fixed head. It cannot be combined with a
    bottom flux. ``bottom_flux_postfire`` replaces ``bottom_flux`` from the fire month on
    (None = same flux throughout).
    """
    outlet_flux: float = 0.0
    outlet_side: Optional[str] = None
    bottom_flux: float = 0.0
    ic_mode: str = "wt"
    ic_wtposition: float = 1.0
    ic_pressure_head: float = -10.0
    bottom_head: Optional[float] = None
    bottom_flux_postfire: Optional[float] = None

    def __post_init__(self):
        if self.bottom_head is not None and (self.bottom_flux or self.bottom_flux_postfire):
            raise ValueError("--bottom-head and --bottom-flux / --bottom-flux-postfire exclude each other")
        sides = ("xmin_bound", "xmax_bound", "ymin_bound", "ymax_bound")
        if self.ic_mode not in ("wt", "pressure"):
            raise ValueError(f"ic_mode must be 'wt' or 'pressure', got {self.ic_mode!r}")
        if self.outlet_side is not None and self.outlet_side not in sides:
            raise ValueError(f"outlet_side must be one of {sides} or None, "
                             f"got {self.outlet_side!r}")
        if self.ic_mode == "wt" and self.ic_wtposition < 0:
            raise ValueError("ic_wtposition is a depth below the surface (>= 0 m)")

    @classmethod
    def from_args(cls, args) -> "BCConfig":
        return cls(outlet_flux=args.outlet_flux, outlet_side=args.outlet_side,
                   bottom_flux=args.bottom_flux, ic_mode=args.ic_mode,
                   ic_wtposition=args.ic_wtposition,
                   ic_pressure_head=args.ic_pressure_head,
                   bottom_head=getattr(args, "bottom_head", None),
                   bottom_flux_postfire=getattr(args, "bottom_flux_postfire", None))

    def bottom_flux_at(self, dt, fire_date) -> float:
        """Bottom flux (m/s) of the calendar month ``dt``; ``dt=None`` is the spin-up."""
        if self.bottom_flux_postfire is None or dt is None:
            return self.bottom_flux
        import pandas as pd
        month, fire = pd.Timestamp(dt).to_period("M"), pd.Timestamp(fire_date).to_period("M")
        return self.bottom_flux_postfire if month >= fire else self.bottom_flux

    @property
    def ic_label(self) -> str:
        if self.ic_mode == "wt":
            return f"WT depth {self.ic_wtposition} m (INDP=4)"
        return f"uniform pressure head {self.ic_pressure_head} m (INDP=0)"

    @property
    def bottom_label(self) -> str:
        if self.bottom_head is not None:
            return f"fixed pressure head {self.bottom_head:g} m"
        if self.bottom_flux_postfire is not None:
            return f"{self.bottom_flux:.1e} m/s, {self.bottom_flux_postfire:.1e} m/s after the fire"
        return (f"{self.bottom_flux:.1e} m/s" if self.bottom_flux != 0.0
                else "disabled (closed)")

    def apply_ic(self, simu) -> None:
        """Set the initial condition on a pyCATHY ``simu``."""
        if self.ic_mode == "pressure":
            simu.update_ic(INDP=0, pressure_head_ini=self.ic_pressure_head)
        else:
            simu.update_ic(INDP=4, WTPOSITION=self.ic_wtposition)
