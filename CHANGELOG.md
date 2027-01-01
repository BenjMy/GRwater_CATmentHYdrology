# Changelog

All notable changes to this repository are documented here. This project
is a **living repo** tied to ongoing GRwater work, so releases mark
snapshots worth citing (e.g. from a TFG report) rather than a stable
public API.

Format loosely follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Once the repo is connected to Zenodo, each tagged release below should
also get a DOI (§1 of the README).

---

## [Unreleased]

### Added
- `--bottom-head H`: pressure head (m) held at every base node (0 = water table at the base, -1 = 1 m below it), so
  water enters or leaves there as the soil needs. Excludes `--bottom-flux`.
- `--bottom-flux-postfire F`: bottom flux from the fire month on; `--bottom-flux` (positive = entering) then applies
  before it and in the spin-up. The applied flux is in `monthly_stats.csv` (`bottom_flux_mm_day`).
- `--etp-dry-months M ...`: calendar months that use `ET_0_dry`, the others use `--etp-ts-column` (`--forcing etp_ts`).
- `--zroot-after M` and `--zroot-change-date D`: one root depth for every vegetation class from the month of D on
  (default August 2020, the first full month after the fire). `--zroot` and `--zroot-factors` apply before it.
- `--scf-lai-k-months` (12 values, January to December): k of SCF = 1 - exp(-k LAI) by month, and
  `--scf-lai-k-months-after` from the month of `--zroot-change-date` on.
- These options are logged and part of the run identity only when used, so earlier runs keep their hash.
- `hyp10_deep_water` (19 runs): water table at or below the 3 m soil, inflow from below, no-fire LAI, seasonal ETp,
  SCF 0.75 (with its no-fire control) and 0.5, 1 m roots after the fire, and resprouting plants (3 m roots kept,
  SCF from LAI), the last two with their no-fire controls. Root depths are assumptions.
  Loam soil with SCF from LAI (k 2) and deeper root uptake, burned and no-fire; the texture is an assumption too.
  Loam over a tighter subsoil (Ks 7.2e-7 m/s below 0.5 m), with and without a lower Ks after the fire, its no-fire
  control, and a water-repellent top 6 cm.
- `--vg-n N`, `--vg-theta-r F`, `--vg-psi-s M` (1/alpha): van Genuchten parameters of the whole soil, in the spin-up
  and every month. Logged and part of the run identity only when used.
- `--cathy-backend scf_variable` (`pipeline_backend.ScfVariableBackend`): CATHY_SCF_LAI sources (pyCATHY version
  `SCF_variable`), pinned to commit `ca75d84`. `--scf` goes into the vegetation table (one SCF per class) and is
  checked in the soil file. `et_output.nc` holds `ACT. TRAN`, `ACT. EVAP` and their sum `ACT. ETRA`; negative
  evaporation (net infiltration on rain days) is set to 0. The per-node debug prints of `etran.f` are removed at
  setup. `monthly_stats.csv` gets `mb_error_pct`, the CATHY water-balance error with root uptake included.
- `--scf-mode lai --scf-lai-k K`: SCF = 1 - exp(-K LAI), recalculated every month (mean of each LAI class),
  the spin-up uses the first month (its vegetation is static). Writes `scf_output.nc` and `scf_class1..5` / `scf_mean` in `monthly_stats.csv`. Logged as
  `scf_mode` (empty = `fixed`; the `SCF` column is then unused), part of the run identity and the skip check.
- `hyp8_SCF_fixed` (SCF 0/0.25/0.5/0.75/1) and `hyp9_SCF_lai` (k 0.5, k 0.3, no-fire LAI control), PMIN -150 m.
- `--cathy-backend with_irr` (`pipeline_backend.WithIrrBackend`): unmodified CATHY_src_WithIrrigation sources,
  ETp alone in ATMBC and rain through the irrigation file, spin-up included. Needs pyCATHY
  `feat/withIrr-on-main`. Logged as `cathy_backend` (empty = `scf_lai`), part of the skip keys, folder tag
  `withIrr`. The backend also aligns the withIrr template with the current setup (15 layers over 3 m, surface
  routing on, solver tolerance) and with the DEM (`hap.in`, `lakes_map`, zone map).
- `hyp7_withIrr` (`lib/hyp7_withIrr.py`, `hypotheses.toml`): `net_forcing` vs `withIrr_rain`, options as hyp4 SW_wet.
- Agramon driver: monthly save and resume (`lib/pipeline_checkpoint.py`). `run_cathy_lai.py` saves the state
  after every spin-up and simulated month in `<path2prj>/_checkpoints/<fingerprint>/`; relaunching with the same
  options and input files continues after the last saved month (new `sim_index`, complete outputs).
  Deleted when the run finishes; `--no-resume` starts from zero. Physics unchanged. Test: `test/test_checkpoint.py`.
- `hyp6_ks_fire` (`lib/hyp6_ks_fire.py`, `hypotheses.toml`): the synthetic Ks/LAI study on Agramon:
  constant-Ks controls vs LAI-, time- (Thomas 2021 rates 4.47 / 13.63 / 3.21) and burn-severity-driven Ks,
  1 and 2 layers (10 runs, anchors as hyp1 ksfire, spin-up from `[common]`). In `run_all_hypotheses.py`.
- Synthetic Ks/LAI study (`lib/synthetic_LAI_Ks`): spin-up, matching the Agramon runs.
  `synthetic_ksfire_LAI.py --spinup-cycles N --spinup-year 2017` cycles that year's forcing with
  pre-fire LAI and Ks (`spinup_permx`) and starts the run from the final psi; writes
  `outputs/spinup_diagnostic.csv`. `scenario.py` turns it on by default (3 x 2017, root suffix
  `_spinup`, `--no-spinup` for the old roots); `deep_wt` and the new `control_2L_nospinup` /
  `lai_2L_nospinup` start cold and are left out of the comparison.
- No-fire counterfactual LAI (`--lai-scenario nofire`, `--lai-nofire-date`; `pipeline_lai.nofire_lai`): from the
  fire date on, each pixel's LAI is its pre-fire mean for that calendar month ("same hillslope, no fire"
  control on the burned mesh). Logged as `lai_scenario` (empty = observed), part of the skip keys,
  forwarded by `run_batch.py`, folder tag `lai-nofire`.
- `hyp5_nofire` (burned vs no-fire) with `[hyp5_nofire.validation] control_variant = "nofire"`: recovery
  metrics compare every other variant with that control. `[<hyp>.validation]` now overrides `[validation]` per hypothesis.

### Changed
- Agramon soil is now 3 m thick everywhere: `setup_dem` uses CATHY `IVERT=0` (`MESH_IVERT` in
  `pipeline_config.py`). It was `IVERT=1`, a flat base 3 m below the lowest surface point, so plot 3 had 3 to 66 m
  of soil and the "0.5 m" top layer of the 2-layer runs was 0.5 to 12 m thick. Logged as `ivert` (empty = 1), part
  of the run identity, the skip checks, the hypothesis manifest and the checkpoint, so older runs are rerun, not reused.
  Test on plot 3 (PMIN -150 m): post-fire ETa changes by 1 % in the 1-layer runs, 2 % in the 2-layer control.
- hyp3 water-table starts: `wt5` replaces `wt0.5`, `wt1` and `wt3`, and `wt5_nospinup` replaces `wt1_nospinup`
  (7 variants, was 9). Starts at 1, 2.5 and 3 m do not solve on the 3 m soil.
- A run with a month that CATHY did not solve to its end, or that has NaN pressure heads, now ends as `failed`
  (outputs are kept). Before, it was logged as finished (hyp3 `wt3` and `wt10`: no month solved).
- `--eta-net-neg-mode` now defaults to `gross` (was `etp`), in `run_cathy_lai.py`, `synthetic_ksfire_LAI.py` and
  `apply_eta_artefact_floor` (`ETA_NET_NEG_MODE_DEFAULT` in `pipeline_config.py`). On days with ETp > rain,
  `ACT. ETRA_patched` is min(ETp, `ACT. ETRA` + rain) instead of ETp, which overwrote soil-limited days. Days with
  rain >= ETp, `ACT. ETRA` and the CATHY simulation do not change. Outputs of earlier runs keep the old column, and
  a run interrupted before this change resumes only with `--eta-net-neg-mode etp`.
- `test_hypotheses.py` brought up to date: hyp5/hyp6 counts, hyp3 no-spin-up controls after the
  spin-up change, fake driver patched through `_run_tee`.
- `lib/` file names follow role prefixes (old names kept as shims: same module object on import,
  and `python old_name.py ...` still runs the new script):
  `run_*` entry points (`Agramon_withLAI_withETp` → `run_cathy_lai`, `scenario_runner` → `run_batch`,
  `post_process` → `run_post_process`), `pipeline_*` = the former `agramon_*` modules (config, forcing, lai,
  mesh, monthly, spinup, ks, checks, outputs, diagnostics, backend, log), `runs_*` run bookkeeping
  (`agramon_registry` → `runs_registry`, `agramon_runlog` → `runs_log`, `run_catalog` → `runs_catalog`,
  `clean_log` → `runs_clean_log`, `backfill_registry` → `runs_backfill`), `hyp_*` (`hypotheses_common` →
  `hyp_common`, `hypothesis_tables` → `hyp_tables`), `analysis_*` (`analysis_ET_compare` →
  `analysis_eta_vs_eb`, `recovery_metrics` → `analysis_recovery`). `plot_*`, `hyp1..4_*`,
  `run_all_hypotheses`, `run_paper_scenarios` unchanged. Output file names (e.g. `recovery_metrics.csv`) unchanged.

### Fixed
- `--ic-wtposition` is now the water-table depth below the surface, as documented (`INDP=4`). It was passed with
  `INDP=3`, a height above the base of the soil. Runs with `--ic-mode wt` need a rerun.
- LAI → vegetation-class thresholds: default `[1.0, 1.5, 2.0, 2.5]` → `[0.25, 0.35, 0.45, 0.55]`
  (`agramon_config.LAI_THRESHOLDS`). Agramon Sentinel-2 LAI is ~0.1-0.7 m² m⁻², so with the old values
  every cell was class 1 in every month and LAI never changed ZROOT / Feddes (the "wrong monthly LAI in
  `veg_map_2016_monthly`" of `todo_ben.md`). Runs made before this fix are not reused by the
  skip-if-done checks (run log, registry hash, hypothesis manifests): rerun them.

### Added
- `--lai-thresholds T1 T2 T3 T4` (driver, `scenario_runner.py`, `lai-thresholds` in `hypotheses.toml`) and
  `lai_thresholds` in `data_paths.toml [vegetation]` (per site); logged in a new `lai_thresholds` run-log
  column (empty = legacy thresholds) and in the hypothesis `manifest.json`.
- Run registry on top of the CSV run log (`agramon_registry.py`): status, seconds, n_months,
  relative `sim_dir`, `param_hash`, `git_commit`, `error_tail`; `backfill_registry.py` for old logs.
- `run_catalog.py` (summary table of runs) and `plot_compare_runs.py` (comparison figures from the log).
- Partial-run detection: runs that stopped early are never reused.
- `manifest.json` of a hypothesis study keeps the stderr tail (`error_tail`) of failed variants.

### Changed
- `--study` of `run_catalog.py`, `plot_compare_runs.py`, `clean_log.py` and the new `post_process.py --study`
  accepts the hypothesis name (`hyp4`, `hyp4_SW`) as well as a folder; resolved from the config by
  `hypotheses_common.resolve_study`.
- Hypothesis figures: variants of one group differ in shade, dash pattern and width (they were all one colour);
  the legend of `response` / `annual` / `eta_vs_EB` is a single wrapped block under the plots; `balance` wraps
  its y labels.
- `manifest.json` stores `sim_dir` relative to the study `prj/` (absolute paths still read).
- `scenario_runner.py` skip check ignores failed, running and partial runs.
- `clean_log.py` and `post_process.py` read relative manifest paths and skip failed/running runs.

### Added
- `lib/data_paths.toml`: every input path in one file (`AGRAMON_DATA_CONFIG` to use another site).
- Two-layer Ks scenario (`--permx-bottom`, `--ks-layer-depth`).
- Hypothesis framework: `hypotheses.toml`, `hyp1_layers_Ks.py` .. `hyp4_SW.py`, `run_all_hypotheses.py`
  (dry-run, validation vs EO energy-balance ETa, plots), `test/test_hypotheses.py`.
- `lib/hypothesis_tables.py`: annual / pre- / post-fire water-balance totals (rain, ETa, recharge, runoff,
  closure), per-variant means, and the recovery hook (`recovery_metrics`, active once a control run is
  configured); `study_report.md` per study; mean ETa / recharge / saturation columns in `summary_metrics.csv`.
- `lib/clean_log.py`: removes the run-log rows (and stale hypothesis-manifest entries) whose scenario
  folder no longer exists; `--dry-run`, backup of the CSV, `--study` / `--all-studies`, `--incomplete`.
- `lib/scenario_runner.py`: Python batch runner (REFACTORING 2.7), same flags as the old shell runner;
  `run_paper_scenarios.py --dry-run` now shows the real driver calls and the runs it would skip.

### Changed
- `run_scenarii_withETp_withLAI_ALL.sh` is a thin wrapper around `scenario_runner.py` (deprecated).
- Skip-if-done check: `--zroot-factors` are compared as the driver logs them (`2`, not `2.0`);
  before, runs with such factors were never skipped.
- `withLAI_results.py` -> `plot_run_results.py`, `results_plotter.py` -> `plot_results_shared.py`.
- Fig 8 (ETa/ETp vs psi) moved into `plot_eta.py`; vegetation colormap fixed (5 classes).

### Removed
- Batch `.log` writing, `to_run_paper.md`, `plot_fig8_ETa_ETp_vs_psi.py`.


---

## [v0.1.0] — TFG Xela — 2026-09-06

First snapshot of the pipeline, corresponding to the state of the code
used for Xela Carracedo's 2026 TFG report.

### Added
- Full pyCATHY pipeline (`Agramon_withLAI_withETp.py`) driving CATHY with
  satellite ETp + rain forcing and monthly LAI-driven vegetation updates,
  for any of the 9 candidate Agramon DEM sub-plots.
- Monthly LAI → 5-class vegetation/root-depth reclassification
  (`lai_to_veg_map`), with salt-and-pepper patch smoothing
  (`smooth_veg_map`).
- Configurable boundary conditions: lateral outlet flux and optional
  free-bottom-drainage Neumann flux (`configure_boundary_conditions`).
- Optional pre-2016 spin-up by cycling one forcing year
  (`run_spinup`).
- Self-registering run log: every run appends its parameters to
  `simulation_log_withETp_withLAI.csv` (`sim_index`) and writes a
  per-run narrative `simulation_log.md` (`MarkdownLog`).
- Batch scripts `run_scenarii_withETp_withLAI.sh` and
  `plot_scenarii_withETp_withLAI.sh` for crossing dem-plot × PMIN ×
  outlet/bottom BC × spin-up and for post-processing scenario runs.

### Fixed
- ETa artefact floor (`apply_eta_artefact_floor`): patches the
  net-forcing ETa artefact so actual ET is floored at ETp when net rain
  ≥ ETp for a cell, without altering the raw `ACT. ETRA` column.


### Known limitations (see README §4.3)
- `Agramon_utils` and `geoutils.uCATHY` are external dependencies not
  included in this repository.

---

<!--
Template for the next entry:

## [vX.Y.Z] — <short name, e.g. TFG defence / plot review> — YYYY-MM-DD

### Added
### Changed
### Fixed
### Removed
-->
