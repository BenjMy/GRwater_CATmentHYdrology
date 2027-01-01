"""
runs_log.py — Run logging and scenario naming
===================================================
GRwater project — Agramon study site

  * ``MarkdownLog`` — per-scenario markdown run log.
  * ``log_simulation`` — shared CSV log (assigns the sim_index).
  * ``build_scenario_dirname`` — self-describing scenario folder name.

Moved verbatim out of run_cathy_lai.py (REFACTORING.md, step 2.1).
"""

from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline_log import get_logger
from runs_registry import safe as _registry_safe, start_run as _registry_start_run

log = get_logger(__name__)

try:
    from geoutils import uCATHY      # private package (author's machine)
except ImportError:                  # fallback so the pipeline also runs elsewhere
    uCATHY = None


def _fallback_log_simulation(log_path, params) -> int:
    """
    Minimal stand-in for ``geoutils.uCATHY.log_simulation``: append one row
    (``sim_index`` first) to the CSV at ``log_path`` and return the new
    sim_index (previous max + 1, starting at 0). The CSV keeps the union of
    old and new columns.
    """
    path = Path(log_path)
    if path.exists() and path.stat().st_size > 0:
        df = pd.read_csv(path)
        idx = int(df["sim_index"].max()) + 1 if "sim_index" in df.columns and len(df) else len(df)
    else:
        df, idx = pd.DataFrame(), 0
    row = pd.DataFrame([{"sim_index": idx, **params}])
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.concat([df, row], ignore_index=True).to_csv(path, index=False)
    return idx


class MarkdownLog:
    """
    Lightweight, append-as-you-go markdown logger for a single simulation
    run — one narrative file mirroring the console output (run config,
    per-step progress, spin-up diagnostics, and a per-month LAI/ETp/solver
    table), so a run can be reviewed later without re-parsing stdout.

    Writes to disk on every call (re-opened in append mode each time)
    rather than buffering in memory, so a crash mid-run still leaves a
    readable partial log instead of losing everything unwritten.
    """

    def __init__(self, path: Path, title: str) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._n_warnings = 0
        self._start_time = datetime.now()
        self._metrics: dict[str, float] = {}
        try:
            with open(self.path, "w") as fh:
                fh.write(f"# {title}\n\n")
                fh.write(f"_Started: {datetime.now():%Y-%m-%d %H:%M:%S}_\n\n")
        except OSError as exc:
            # Logging failures should never abort the simulation itself.
            log.warning(f"  WARNING: could not open markdown log at {self.path} ({exc}) "
                  f"— continuing without it.")

    def _write(self, text: str) -> None:
        try:
            with open(self.path, "a") as fh:
                fh.write(text)
        except OSError as exc:
            log.warning(f"  WARNING: markdown log write failed ({exc}).")

    def section(self, title: str) -> None:
        self._write(f"\n## {title}\n\n")

    def subsection(self, title: str) -> None:
        self._write(f"\n### {title}\n\n")

    def meta(self, items: dict) -> None:
        """Key/value bullet list — run parameters, step summaries, etc."""
        for k, v in items.items():
            self._write(f"- **{k}**: {v}\n")

    def line(self, text: str = "") -> None:
        self._write(f"{text}\n")

    def bullet(self, text: str) -> None:
        self._write(f"- {text}\n")

    def warn(self, text: str) -> None:
        self._n_warnings += 1
        self._write(f"- ⚠️ **WARNING**: {text}\n")

    def table_header(self, headers: list) -> None:
        self._write("\n| " + " | ".join(headers) + " |\n")
        self._write("|" + "|".join(["---"] * len(headers)) + "|\n")

    def table_row(self, cells: list) -> None:
        self._write("| " + " | ".join(str(c) for c in cells) + " |\n")

    def fixes_applied(self, fixes: list) -> None:
        """
        Document known pipeline patches active for this run — written once,
        near the top of the log, so a run's markdown self-describes which
        fixes were in effect without needing to diff the script against git.
        """
        self.section("Known fixes applied")
        for fx in fixes:
            self.bullet(fx)

    def add_metric(self, name: str, value: float) -> None:
        """
        Accumulate a running numeric total across the whole run (e.g. cells
        patched per month) without the caller needing to track it manually.
        Automatically rolled into the summary written by close().
        """
        self._metrics[name] = self._metrics.get(name, 0) + value

    def close(self, summary: dict | None = None) -> None:
        elapsed = datetime.now() - self._start_time
        self.section("Run summary")
        merged = dict(summary) if summary else {}
        merged.update(self._metrics)
        merged["Warnings logged"] = self._n_warnings
        merged["Elapsed"] = str(elapsed).split(".")[0]  # drop microseconds
        self.meta(merged)
        self._write(f"\n---\n\n_Finished: {datetime.now():%Y-%m-%d %H:%M:%S}_\n")


def log_simulation(log_path: Path, start_year: int, end_year: int,
                   zroot: float, pmin: float, watershed_nb: int,
                   with_lai: int, outlet_flux: float = None,
                   bottom_flux: float = None, spinup: str = None,
                   ic_mode: str = None, ic_wtposition: float = None,
                   ic_pressure_head: float = None,
                   zroot_factors: list = None,
                   permx: float = None,
                   permy_ratio: float = None,
                   permz_ratio: float = None,
                   scf: float = None,
                   pcana: float = None,
                   pcref: float = None,
                   pcwlt: float = None,
                   pz: float = None,
                   omgc: float = None,
                   feddes_crop: str = None,
                   forcing_mode: str = None,
                   etp_ts_column: str = None,
                   etp_ts_feature_id: int = None,
                   ks_fire: str = None,
                   lai_thresholds: list = None,
                   lai_scenario: str = None,
                   cathy_backend: str = None,
                   ivert: int = None,
                   bottom_head: float = None,
                   bottom_flux_postfire: float = None,
                   etp_dry_months: list = None,
                   vg_n: float = None,
                   vg_theta_r: float = None,
                   vg_psi_s: float = None,
                   zroot_after: str = None,
                   scf_k_months: str = None,
                   scf_mode: str = None) -> int:
    """Register parameters in the shared CSV log and return the sim_index.

    outlet_flux / bottom_flux / spinup / ic_* are recorded too (not just
    used to tag the folder name) so `--list-scenarios` and the CSV itself
    are enough to compare runs without having to parse folder names — and
    so batch runners can tell whether a given parameter combination
    (including initial condition) has already been logged, e.g. to skip
    re-running scenarios that already completed successfully.

    zroot_factors / permx / permy_ratio / permz_ratio are logged the same
    way — a run's root-depth mapping and Ks override (incl. anisotropy)
    are as much a part of its identity as ZROOT or PMIN, so they belong
    in the CSV rather than only ever showing up in the console/markdown
    log.

    pcana/pcref/pcwlt/pz/omgc/feddes_crop are the remaining Feddes (FP_map)
    parameters, logged the same way for the same reason — resolved once via
    ``feddes_params_from_args(args)`` at the call site, not recomputed here.

    ``scf`` (normally just ``args.scf``) is logged too, since it changes
    which ET-partitioning approach was actually used.

    ``forcing_mode`` ("era5" | "etp" | "etp_ts") is part of a run's identity
    too. ``etp_ts_column`` / ``etp_ts_feature_id`` are only logged for
    "etp_ts" runs (None otherwise). Rows logged before these columns existed
    were all satellite-ETp runs, i.e. an empty/NaN forcing_mode means "etp".

    ``lai_thresholds`` (LAI -> vegetation class boundaries) is logged as
    "0.25,0.35,0.45,0.55". Rows logged before this column existed used the
    legacy [1, 1.5, 2, 2.5] (pipeline_config.LEGACY_LAI_THRESHOLDS).

    ``lai_scenario`` is "observed" or e.g. "nofire@2020-07-01" (pipeline_lai.lai_scenario_key);
    rows logged before this column existed are observed-LAI runs.

    ``cathy_backend`` (pipeline_backend.BACKENDS); an empty value means "scf_lai".

    ``scf_mode`` is "fixed" or e.g. "lai_k0.5" (pipeline_config.scf_mode_key; ``scf`` is then unused);
    an empty value means "fixed".

    ``ivert`` is the mesh geometry (pipeline_config.MESH_IVERT); an empty value means 1 (flat base).

    ``bottom_head`` / ``bottom_flux_postfire`` / ``etp_dry_months`` ("10,11,12") are empty when unused,
    like ``vg_n`` / ``vg_theta_r`` / ``vg_psi_s`` (van Genuchten overrides; empty = pyCATHY default).
    """
    params = {
        "start_year":   start_year,
        "end_year":     end_year,
        "ZROOT":        zroot,
        "PMIN":         pmin,
        "SCF":          scf,
        "watershed_nb": watershed_nb,
        "withLAI":      with_lai,
        "outlet_flux":  outlet_flux,
        "bottom_flux":  bottom_flux,
        "spinup":       spinup,
        "ic_mode":          ic_mode,
        "ic_wtposition":    ic_wtposition,
        "ic_pressure_head": ic_pressure_head,
        "zroot_factors": (",".join(f"{v:g}" for v in zroot_factors)
                           if zroot_factors is not None else None),
        "permx":        permx,
        "permy_ratio":  permy_ratio if permx is not None else None,
        "permz_ratio":  permz_ratio if permx is not None else None,
        "PCANA":        pcana,
        "PCREF":        pcref,
        "PCWLT":        pcwlt,
        "PZ":           pz,
        "OMGC":         omgc,
        "feddes_crop":  feddes_crop,
        "forcing_mode":      forcing_mode,
        "etp_ts_column":     etp_ts_column if forcing_mode == "etp_ts" else None,
        "etp_ts_feature_id": etp_ts_feature_id if forcing_mode == "etp_ts" else None,
        # post-fire Ks setup (pipeline_ks.ks_key); rows logged before this column
        # existed were all static-Ks runs, i.e. an empty value means "off"
        "ks_fire":           ks_fire,
        "lai_thresholds":    (",".join(f"{float(v):g}" for v in lai_thresholds)
                              if lai_thresholds is not None else None),
        "lai_scenario":      lai_scenario,
        "cathy_backend":     cathy_backend,
        "scf_mode":          scf_mode,
        "ivert":             ivert,
        "bottom_head":          bottom_head,
        "bottom_flux_postfire": bottom_flux_postfire,
        "etp_dry_months":       ",".join(map(str, etp_dry_months)) if etp_dry_months else None,
        "vg_n":                 vg_n,
        "vg_theta_r":           vg_theta_r,
        "vg_psi_s":             vg_psi_s,
        "zroot_after":          zroot_after,
        "scf_k_months":         scf_k_months,
    }
    if uCATHY is not None:
        sim_index = uCATHY.log_simulation(log_path, params)
    else:
        sim_index = _fallback_log_simulation(log_path, params)
    # registry columns (status=running, param_hash, created_at, git_commit); never stops a run
    _registry_safe(_registry_start_run, log_path, sim_index, params)
    log.info(f"  sim_index = {sim_index}  (withLAI={with_lai})")
    return sim_index


def build_scenario_dirname(sim_index: int, dem_plot: int,
                           outlet_flux: float, bottom_flux: float,
                           no_spinup: bool, spinup_cycles: int,
                           pmin: float, ic_mode: str = "wt",
                           forcing_tag: str = "") -> str:
    """
    Human-readable, self-describing scenario folder name.

    ``scenario_<sim_index>`` stays the root/prefix of the name — every
    place that keys off the CSV-assigned sim_index (post-processing
    scripts, --scenario N, log lookups) keeps working unchanged — but a
    short tag is appended describing the axes that actually differ
    between batch runs (dem-plot, outlet/bottom BC, spin-up, PMIN,
    initial condition), so scenarios run with different args can be told
    apart, and compared, just by reading folder names side by side
    instead of cross-referencing the CSV log for every one of them.

    ``ic_mode`` is included so runs that only differ by --ic-mode (wt vs
    pressure) get distinct folders/tags instead of silently colliding —
    previously two such runs shared the same tag (differing only by the
    sim_index prefix), which also made them indistinguishable to any
    "has this combination already run?" check based on the tag alone.

    ``forcing_tag`` is appended only for non-default forcings (currently the
    "etp_ts" runs, e.g. ``forcing-etpts-wet-fid1``), so legacy satellite-ETp
    folder names stay exactly as they were.

    e.g. scenario_7_plot2_outlet-free_bottom-closed_spinup-on3c_pmin-3.0_ic-wt
    """
    outlet_label = "closed" if outlet_flux == 0 else "free"
    bottom_label = "closed" if bottom_flux == 0 else "free"
    spinup_label = "off" if no_spinup else f"on{spinup_cycles}c"
    pmin_label = f"{pmin:g}".replace("-", "m").replace("+", "").replace(".", "p")
    tag = (f"plot{dem_plot}"
           f"_outlet-{outlet_label}"
           f"_bottom-{bottom_label}"
           f"_spinup-{spinup_label}"
           f"_pmin-{pmin_label}"
           f"_ic-{ic_mode}")
    if forcing_tag:
        tag += f"_{forcing_tag}"
    return f"scenario_{sim_index}_{tag}"
