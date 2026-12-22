"""
pipeline_backend.py - CATHY build/run abstraction (REFACTORING.md 3.2)
======================================================================
A ``CathyBackend`` knows how to create the pyCATHY project, write one month of forcing,
run the processor and read the actual ET.

``scf_lai``   CATHY 1.0.0 sources (SCF / psi-min + LAI vegetation), ATMBC = rain - ETp.
``with_irr``  unmodified CATHY_src_WithIrrigation sources, ATMBC = -ETp and rain through
              ``other-dem/irrigation_map``. Needs the pyCATHY branch ``feat/withIrr-on-main``.

The withIrr sources add the irrigation to ATMPOT before the root uptake is computed
(atmone.f / atmnxt.f), so ``with_irr`` is expected to report the same net-of-rain ETa as
``scf_lai`` (TO-DO.md 5.2); hyp7_withIrr checks it on Agramon.

``scf_variable``  CATHY_SCF_LAI sources (pyCATHY version "SCF_variable"): SCF is one float per
              vegetation class, root uptake skips a surface layer already at PMIN, and evaporation
              and transpiration are both written. The ``scf_lai`` sources write transpiration only,
              so their ACT. ETRA is 0 at SCF = 0. Forcing and template are those of ``scf_lai``.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from pipeline_log import get_logger

log = get_logger(__name__)

BACKENDS = ("scf_lai", "with_irr", "scf_variable")
FOLDER_TAGS = {"with_irr": "withIrr", "scf_variable": "scfVar"}   # scenario folder name
# scf_variable: sources pinned to a commit, so that all runs use the same code
SCF_SRC_URL = "https://github.com/CATHY-Org/CATHY_SCF_LAI.git"
SCF_SRC_COMMIT = "ca75d84604c190608df4882fb01789ff1576c896"
PRJ_NAME = "my_cathy_prj"  # pyCATHY's default project name
IRR_SW_ALWAYS = 1.01      # irrigation applies where Sw < IRR_SW: above 1 = never withheld
RIVULET_SPACING = 0.5      # m, value of the default sources' hap.in
# Vertical mesh and solver options that the pipeline takes from the default sources' template
# (CATHY_src_org ef54607). The withIrr template differs (9 layers over 6 m, no surface routing).
DEFAULT_LAYERS = dict(nstr=15, base=3.0, zratio=[0.002, 0.004, 0.006, 0.008, 0.01, 0.01, 0.02, 0.02,
                                                 0.05, 0.05, 0.1, 0.1, 0.2, 0.2, 0.22])
DEFAULT_PARM = dict(ISIMGR=2, VELREC=0, TOLUNS=1e-4)


class CathyBackend:
    name = "abstract"

    def create_simu(self, sim_dir):
        raise NotImplementedError

    def prepare_layers(self, simu, delta_x, delta_y):
        """Vertical mesh, called before update_prepo_inputs (which sizes the arrays from it)."""

    def prepare_mesh(self, simu):
        """Extra prepro inputs, called between update_prepo_inputs and the mesh creation."""

    def write_forcing(self, simu, t_month, net, rain=None):
        """One month of forcing: ``net`` = rain - ETp and ``rain``, 1-D, m/s."""
        simu.update_atmbc(HSPATM=1, IETO=1, time=t_month, netValue=net)

    def run_month(self, simu, dtmin, dtmax, deltat):
        simu.run_processor(
            IPRT1=2,
            DTMIN=dtmin,
            DTMAX=dtmax,
            DELTAT=deltat,
            TRAFLAG=0,
            verbose=False,
        )

    def read_et(self, simu):
        """Actual ET table (time_sec, SURFACE NODE, X, Y, ACT. ETRA)."""
        return simu.read_outputs("ET")

    def month_diagnostics(self, simu) -> dict:
        """Extra columns of monthly_stats.csv for the month just run."""
        return {}


class ScfLaiBackend(CathyBackend):
    """Default sources, rain and ETp combined in ATMBC."""
    name = "scf_lai"

    def create_simu(self, sim_dir):
        from pyCATHY import cathy_tools
        return cathy_tools.CATHY(dirName=str(sim_dir))


class WithIrrBackend(CathyBackend):
    """withIrr sources, ETp in ATMBC and rain in the irrigation file."""
    name = "with_irr"

    def create_simu(self, sim_dir):
        from pyCATHY import cathy_tools
        if not hasattr(cathy_tools.CATHY, "update_irrigation_map"):
            raise RuntimeError("--cathy-backend with_irr needs the pyCATHY branch "
                               "feat/withIrr-on-main (no CATHY.update_irrigation_map here)")
        return cathy_tools.CATHY(dirName=str(sim_dir), version="withIrr")

    def prepare_layers(self, simu, delta_x, delta_y):
        simu.update_dem_parameters(delta_x=delta_x, delta_y=delta_y, **DEFAULT_LAYERS)

    def prepare_mesh(self, simu):
        simu.update_parm(**DEFAULT_PARM)
        # hap.in: (1) the shipped mpar.f90 does not read the Strahler line pyCATHY writes, and
        # (2) the template's 2 m rivulet spacing does not divide the 5 m DEM cells. Either one stops
        # the preprocessor, and the solver then silently uses the template's drainage maps.
        hap = Path(simu._prepro_path("hap.in"))
        lines = hap.read_text().splitlines(keepends=True)
        if "strahler" not in (hap.parent / "src" / "mpar.f90").read_text(errors="ignore").lower():
            lines = [ln for ln in lines if "strahler" not in ln.lower()]
        lines = [f"Rivulet spacing = {RIVULET_SPACING:.3f}\n" if ln.lower().startswith("rivulet spacing")
                 else ln for ln in lines]
        hap.write_text("".join(lines))
        # these sources count the catchment cells from the zone map (0 = outside), not from the DEM
        dem = np.asarray(simu.DEM, dtype=float)
        simu.update_zone(np.where(np.isfinite(dem) & (dem != -9999), 1, 0))
        # the sources ship a 75 x 10 lakes_map; the solver crashes if it does not fit the DEM
        simu.update_lakes_map(np.zeros((int(simu.hapin["M"]), int(simu.hapin["N"])), dtype=int))

    def write_forcing(self, simu, t_month, net, rain=None):
        if rain is None:
            raise ValueError("with_irr needs rain and ETp separately (--forcing etp or etp_ts)")
        net, rain = np.asarray(net, dtype=float), np.asarray(rain, dtype=float)
        simu.update_atmbc(HSPATM=1, IETO=1, time=t_month, netValue=net - rain)
        simu.update_irrigation_map(times=t_month, rates=rain, irr_sw=IRR_SW_ALWAYS, irr_flag=1)

    def read_et(self, simu):
        # these sources write the actual ET to unit 1178, which pyCATHY moves to output/detout_1178
        from pyCATHY.importers import cathy_outputs
        return cathy_outputs.read_fort777(
            os.path.join(simu.workdir, simu.project_name, "output", "detout_1178"))


def fetch_sources(dest: Path, url: str = SCF_SRC_URL, commit: str = SCF_SRC_COMMIT) -> None:
    """Copy exactly ``commit`` of a CATHY source repository into ``dest``."""
    with tempfile.TemporaryDirectory() as tmp:
        for cmd in (["init", "-q"], ["fetch", "-q", "--depth", "1", url, commit],
                    ["checkout", "-q", "FETCH_HEAD"]):
            subprocess.run(["git", *cmd], cwd=tmp, check=True)
        shutil.copytree(tmp, dest, dirs_exist_ok=True, ignore=shutil.ignore_patterns(".git*"))


def silence_etran(path: Path) -> None:
    """Comment out the per-node debug prints of etran.f (pyCATHY keeps the whole stdout in memory).
    The message printed before a STOP is kept."""
    text = path.read_text(errors="surrogateescape")
    text, n = re.subn(r"^ {6,}write\(6,\*\) '(?:I|ZROOT)=.*\n(?: {5}[^ \n].*\n)*",
                      lambda m: "".join("C" + ln for ln in m.group(0).splitlines(keepends=True)),
                      text, flags=re.M)
    if n != 3:
        raise RuntimeError(f"{path}: expected 3 debug prints, found {n} (sources changed?)")
    path.write_text(text, errors="surrogateescape")


class ScfVariableBackend(CathyBackend):
    """CATHY_SCF_LAI sources: float SCF per vegetation class."""
    name = "scf_variable"

    def create_simu(self, sim_dir):
        from pyCATHY import cathy_tools
        prj = Path(sim_dir) / PRJ_NAME
        if not (prj / "src").exists():     # otherwise pyCATHY clones the moving main branch
            fetch_sources(prj)
            silence_etran(prj / "src" / "etran.f")
        return cathy_tools.CATHY(dirName=str(sim_dir), prj_name=PRJ_NAME, version="SCF_variable")

    def read_et(self, simu):
        """ACT. ETRA = ACT. TRAN + ACT. EVAP. When rain exceeds ETp these sources report the net
        infiltration as negative evaporation: it is set to 0."""
        df = simu.read_outputs("ET").copy()
        missing = {"ACT. TRAN", "ACT. EVAP"} - set(df.columns)
        if missing:
            raise RuntimeError(f"fort.777 has no {sorted(missing)}: not the SCF_variable sources")
        df["ACT. EVAP"] = df["ACT. EVAP"].clip(lower=0)
        df["ACT. ETRA"] = df["ACT. TRAN"] + df["ACT. EVAP"]
        return df

    def month_diagnostics(self, simu) -> dict:
        prj = Path(simu.workdir) / simu.project_name
        return {"mb_error_pct": mass_balance_error_pct(prj / "output" / "mbeconv", prj / "fort.666")}


def mass_balance_error_pct(mbeconv: Path, rwu: Path) -> float:
    """Water-balance error at the end of a CATHY run, % of the initial volume. ``mbeconv`` leaves out
    the root uptake, so the uptake (``fort.666``: time, total rate) is subtracted from its error."""
    with open(mbeconv) as fh:
        v0 = float(fh.readline().split("=")[1])
    mb = np.loadtxt(mbeconv, ndmin=2)
    up = np.loadtxt(rwu, usecols=(0, 1), ndmin=2)
    uptake = float(np.sum(np.diff(up[:, 0], prepend=0.0) * up[:, 1]))
    return 100 * (float(mb[-1, -2]) - uptake) / v0


def get_backend(name: str = "scf_lai") -> CathyBackend:
    if name == "scf_lai":
        return ScfLaiBackend()
    if name == "with_irr":
        return WithIrrBackend()
    if name == "scf_variable":
        return ScfVariableBackend()
    raise ValueError(f"unknown CATHY backend {name!r}; choose from {BACKENDS}")
