"""
pipeline_checkpoint.py - monthly save / resume of an Agramon run
================================================================
A run that is cut off (machine stopped, Ctrl-C, crash) continues from the last saved month
instead of starting again. Physics and outputs are unchanged.

    <path2prj>/_checkpoints/<fingerprint>/
        meta.json          options, input-file hashes and git commit of the run that wrote it
        spinup.pkl         last finished spin-up month + its final pressure head
        month_YYYYMM.pkl   what that month added to the outputs + its final pressure head

The fingerprint covers every option that can change the results and the CONTENT of the input
files, so a run never resumes from a different configuration. It does not cover the code version:
resuming with another git commit prints a warning (``--no-resume`` starts from zero).

A resumed run gets a new ``sim_index`` and scenario folder, which holds the complete outputs
(saved months + new ones). The checkpoint is deleted when the run finishes.
"""
from __future__ import annotations

import hashlib
import json
import os
import pickle
import shutil
from pathlib import Path

from pipeline_config import MESH_IVERT
from pipeline_log import get_logger

log = get_logger(__name__)

CHECKPOINT_VERSION = 1
# options that do not change the simulated results
IGNORED_OPTIONS = {"path2prj", "log_file", "log_level", "log_to_file", "no_plots", "debug",
                   "post_plots", "post_et_csv", "save_monthly", "mesh_props", "no_resume"}
RECORD_LISTS = ("psi_records", "sw_records", "et_records", "all_recharge_recs",
                "all_hgraph_recs", "stats_records")
RECORD_DICTS = ("veg_map_history", "lai_history")


def file_hash(path) -> str:
    """sha256 of a file, or 'missing'."""
    path = Path(path)
    if not path.is_file():
        return "missing"
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fingerprint(args, input_files=()) -> tuple[str, dict]:
    """``(16-char id, description)`` of a run: its options and the content of its input files."""
    desc = {
        "version": CHECKPOINT_VERSION,
        "mesh_ivert": MESH_IVERT,        # a saved pressure head belongs to one mesh
        "options": {k: v for k, v in sorted(vars(args).items()) if k not in IGNORED_OPTIONS},
        "inputs": {Path(f).name: file_hash(f) for f in input_files},
    }
    text = json.dumps(desc, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16], desc


def _dump(obj, path: Path) -> None:
    """Pickle through a temporary file, so an interrupted write never leaves a broken file."""
    tmp = path.with_suffix(".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def _load(path: Path):
    """The pickled object, or None when the file is missing or unreadable."""
    if not path.exists():
        return None
    try:
        with open(path, "rb") as fh:
            return pickle.load(fh)
    except Exception as exc:  # noqa: BLE001
        log.warning(f"  WARNING: unreadable checkpoint {path.name} ({exc}), ignored")
        return None


class Checkpoint:
    """Saved state of one run. ``pending_psi`` is the restored pressure head that the next CATHY
    run must start from; it is None once used, and psi is then read from CATHY's own output."""

    def __init__(self, path2prj, args, input_files=(), resume: bool = True, commit: str = ""):
        fp, desc = fingerprint(args, input_files)
        self.dir = Path(path2prj).resolve() / "_checkpoints" / fp
        self.pending_psi = None
        if not resume and self.dir.exists():
            shutil.rmtree(self.dir)
        self.dir.mkdir(parents=True, exist_ok=True)
        meta = self.dir / "meta.json"
        if meta.exists():
            old = json.loads(meta.read_text()).get("git_commit", "")
            log.info(f"  Checkpoint found: {self.dir}")
            if old != commit:
                log.warning(f"  WARNING: checkpoint written by code version {old or 'unknown'}, "
                            f"now {commit or 'unknown'} (--no-resume starts from zero)")
        else:
            meta.write_text(json.dumps({**desc, "git_commit": commit}, indent=1, default=str))

    # -- pressure head ---------------------------------------------------------
    def warm_start_psi(self, simu):
        """Pressure head the next CATHY run starts from (restored, else the last one simulated)."""
        if self.pending_psi is not None:
            psi, self.pending_psi = self.pending_psi, None
            return psi
        return simu.read_outputs("psi").copy().iloc[-1].values

    # -- spin-up ---------------------------------------------------------------
    def save_spinup(self, simu, cycle: int, month: int, outlet_psi: list) -> None:
        self._safely(f"spin-up {cycle}/{month:02d}", lambda: _dump(
            {"cycle": cycle, "month": month, "outlet_psi": list(outlet_psi),
             "psi": self._last_psi(simu)}, self.dir / "spinup.pkl"))

    def load_spinup(self):
        """``(cycle, month, outlet_psi)`` of the last saved spin-up month, or None."""
        s = _load(self.dir / "spinup.pkl")
        if s is None:
            return None
        self.pending_psi = s["psi"]
        return s["cycle"], s["month"], s["outlet_psi"]

    # -- monthly loop ----------------------------------------------------------
    def _month_file(self, dt) -> Path:
        return self.dir / f"month_{dt:%Y%m}.pkl"

    def has_month(self, dt) -> bool:
        return self._month_file(dt).exists()

    @staticmethod
    def mark(st) -> dict:
        """Lengths of the record lists before a month (see ``save_month``)."""
        return {k: len(getattr(st, k)) for k in RECORD_LISTS}

    def save_month(self, simu, st, dt, mark: dict, ran: bool) -> None:
        """Save what month ``dt`` added to ``st`` since ``mark``; ``ran`` False = no forcing."""
        self._safely(f"{dt:%Y-%m}", lambda: _dump({
            "ran": ran,
            "lists": {k: getattr(st, k)[mark[k]:] for k in RECORD_LISTS},
            "dicts": {k: {dt: getattr(st, k)[dt]} for k in RECORD_DICTS if dt in getattr(st, k)},
            "active_zones_prev": st.active_zones_prev,
            "psi": self._last_psi(simu) if ran else None,
        }, self._month_file(dt)))

    def restore_month(self, st, dt):
        """Put month ``dt`` back into ``st``. True/False = the saved month ran / was skipped,
        None = nothing usable (simulate from here)."""
        s = _load(self._month_file(dt))
        if s is None:
            return None
        for k, recs in s["lists"].items():
            getattr(st, k).extend(recs)
        for k, recs in s["dicts"].items():
            getattr(st, k).update(recs)
        st.active_zones_prev = s["active_zones_prev"]
        if s["ran"]:
            self.pending_psi = s["psi"]
        return s["ran"]

    # -- helpers ---------------------------------------------------------------
    @staticmethod
    def _last_psi(simu):
        return simu.read_outputs("psi").iloc[-1].values.copy()

    @staticmethod
    def _safely(what: str, fn) -> None:
        """A checkpoint that cannot be written never stops the run."""
        try:
            fn()
        except Exception as exc:  # noqa: BLE001
            log.warning(f"  WARNING: checkpoint of {what} not saved ({exc})")

    def discard(self) -> None:
        """Delete the checkpoint (the run is finished)."""
        shutil.rmtree(self.dir, ignore_errors=True)
