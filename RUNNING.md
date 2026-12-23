# Running the scenarios and plotting them (GRwater / Agramon)

All commands run from `lib/` unless stated. Placeholders: `<LIKE_THIS>` = fill in; items marked **[MISSING]** do not exist yet in the repo.
Do **not** use `--forcing era5` for the paper runs (agreed). **Default is now `--forcing etp_ts`** (CSV ETp series, uniform over pixels, + rain raster; options `--etp-ts-column ET_0_wet|ET_0_dry`, `--etp-ts-feature-id <ID>`); `--forcing etp` (satellite ET0 + TP rasters) stays available.

## 0. Setup (once per machine)

```bash
export AGRAMON_ROOT=<NEXTCLOUD_ROOT>              # contains GRwater/, BenCSIC/ ; default = old auto-detection
export AGRAMON_PATH_ET=<DIR_WITH_ET0_TP_NC>       # optional override (…/GRwater/data/satellite/Agramon)
export AGRAMON_LAI_PATH=<DIR_WITH_LAI_INPUTS>     # optional override
export AGRAMON_MODULE_PATH=<PATH>/GRwater_geophy   # optional, analysis scripts
export AGRAMON_WB_PRJ_ROOT=<PATH>/SSHydro_withETp_withLAI   # optional, analysis_eta_vs_eb.py
pip install -e <PATH>/pycathy_wrapper             # install pyCATHY from source (not pip)
pip install tomli                                 # only if Python < 3.11 (run_paper_scenarios.py, scenario.py --config)
python test/test_smoke_agramon.py                 # must end with "smoke test OK"
```

## A. Real catchment (Agramon plots), run + plot

**A1. List / dry-run the paper scenarios (`paper_scenarios.toml`)**
```bash
python run_paper_scenarios.py --list
python run_paper_scenarios.py --dry-run                    # default tag "paper"
```

**A2. Run them** (each call = `run_batch.py`, which loops dem-plot × PMIN × outlet × bottom × spin-up)
```bash
python run_paper_scenarios.py --only paper_good            # one scenario or tag
python run_paper_scenarios.py --only all --skip experimental --stop-on-error
python run_paper_scenarios.py --only paper_good --extra --forcing etp_ts --etp-ts-column ET_0_dry --etp-ts-feature-id <FEATURE_ID> --start-year 2018
```
Single run, directly:
```bash
python run_cathy_lai.py --forcing etp_ts --etp-ts-feature-id <FEATURE_ID> --dem-plot 3 --pmin -50 --outlet-flux 0 --permx 1e-4 \
    --eta-net-neg-mode gross|etp|off --save-monthly --mesh-props --log-level INFO
```
`--eta-net-neg-mode gross` is the default: `ACT. ETRA_patched` = min(ETp, `ACT. ETRA` + rain) when ETp > rain. The old default `etp` sets it to ETp on those days, even when the soil is dry. Runs made with the old default keep their old column: check the mode in `simulation_log.md`.

**Interrupted runs resume.** Relaunch the same command (or the same hypothesis / paper batch): the run continues after its last saved month, spin-up included. The state is in `<path2prj>/_checkpoints/` and is deleted when the run finishes. Changed options or input files start a new run; `--no-resume` forces a start from zero. With `--save-monthly`, the per-month files of the restored months stay in the interrupted run's folder.

Each run writes in `<path2prj>/outputs/<scenario_dir>/`: `*_output.nc`, `monthly_stats.csv`, `run_summary.png`, `water_balance.png`, `simulation_log.md`. One row per run goes to `simulation_log_withETp_withLAI.csv` (`sim_index`).

**Clean the log after deleting scenario folders** (drops the rows whose `scenario_<sim_index>_*` folder is gone; writes a `.bak-<date>` copy first)
```bash
python runs_clean_log.py --dry-run                         # report only (exit code 2 if something would go)
python runs_clean_log.py                                   # default log + project
python runs_clean_log.py --study hyp1                      # a hypothesis study by name (or its folder): log, prj/, manifest.json
python runs_clean_log.py --all-studies                     # every study folder of the hypotheses out_root
python runs_clean_log.py --incomplete                      # also drop runs without et/psi/sw_output.nc
```

**A3. Post-process / plot** (also available inside the run: add `--post-plots [--post-et-csv <ETA_CSV>]` to `run_cathy_lai.py`, or `--extra --post-plots` with `run_paper_scenarios.py`; `run_summary.png` / `water_balance.png` (incl. the applied-Ks panel) are refreshed every month during the run anyway)
```bash
python run_post_process.py                                  # every sim_index in the log CSV
python run_post_process.py --scenario 7 8 --forcing etp_ts --dem-res 5
python run_post_process.py --scenario 7 --et-csv <ETA_CSV_FROM_HECTOR> --monthly-ts
```
Hypothesis studies: `python run_post_process.py --study hyp4 [--scenario 0 1] [--list]` (name looked up under the hypotheses out_root; a folder path also works); compare runs with `python plot_compare_runs.py --study hyp4`, list them with `python runs_catalog.py --study hyp4 --metrics`.
(`./plot_scenarii_withETp_withLAI.sh` is now a thin wrapper around `run_post_process.py`.)
`run_post_process.py` calls `plot_run_results.py` (maps, hydro, monthly) and `analysis_eta_vs_eb.py` (ETa/ETp, validation panel Fig I) per scenario; figures go to `../Analysis/ET_compare/<scenario_dir>/`.
`<ETA_CSV_FROM_HECTOR>` **[MISSING]**: Hector's ETa data, `--et-csv` default is `agramon_treatments_ET.csv`.

Fig. 8 (ETa/ETp vs shallow psi) is now produced by `plot_run_results.py` for every scenario (Fig 7k, code in `plot_eta.py`). `plot_eta.py`, `plot_maps.py`, `plot_monthly.py` are libraries used by `plot_run_results.py`, not CLIs.

## B. Post-fire Ks curves (theory, no run needed)

`plot_ks_scenarios.py` reads **no simulation output**: it only draws the Ks(t) equations (`ks_fire_utils`) for the dates you give, so it is not part of A3 (which post-processes finished runs). Use it to choose/justify the scenarios before running them.

```bash
python plot_ks_scenarios.py --fire-date <YYYY-MM-DD> --start <YYYY-MM-DD> --end <YYYY-MM-DD> --out ks_scenarios.png
```
Draws Ks(t) for all modes (time / lai / burn_severity) and presets (upper_bound, median, lower_bound, overall_average).
**[MISSING]**: final scenario list and LAI anchors (TO-DO §4), control catchment `<CONTROL_FEATURE_ID>`, recovery thresholds (`analysis_recovery.py`: tol 0.1 / sustain 3 are placeholders).

## C. Synthetic Ks/fire study (no data needed), run + plot

```bash
cd synthetic_LAI_Ks
python synthetic_ksfire_LAI.py --smoke-test                 # one tiny run
python scenario.py --list
python scenario.py --dry-run
python scenario.py --root <OUT_ROOT> --jobs 3                       # default set + comparison
python scenario.py --root <OUT_ROOT> --only control_2L control_ks_median_2L time_median_2L control_ks_lower_2L time_lower_2L lai_2L --wet   # each time_* preset needs its control_ks_* (same unburned Ks)
python scenario.py --root <OUT_ROOT> --quick --wet                  # 5x5 grid sanity run
python scenario.py --wet --only default spinup                      # spin-up ON by default (3 x 2017, root ..._spinup); spinup tag = cold-start checks
python scenario.py --no-spinup                                      # old cold-start behaviour and roots
python scenario.py --root <OUT_ROOT> --config <MY_SCENARIOS.toml>   # custom, see scenario.py docstring
```
Plot / compare (also run automatically at the end of `scenario.py` unless `--no-compare`):
```bash
python synthetic_ksfire_analysis.py --root <OUT_ROOT> --out <OUT_ROOT>/_comparison --fire-date <YYYY-MM-DD> --exclude deep_wt control_2L_nospinup lai_2L_nospinup
python synthetic_ksfire_analysis.py --slopes <ROOT_SLOPE1> <ROOT_SLOPE2> --out <OUT_SLOPES>
python scenario.py --root <OUT_ROOT> --compare-only
```
Output `<OUT_ROOT>/_comparison/`: `fig_cmp_*.png` (incl. `fig_cmp_eta_variants.png`: net / raw / gross ETa), `summary_*.csv`.
Extra scenarios (severity, Ks anchors, recovery rate, vegetation speed, topsoil, wet IC): `python scenario.py --config scenarios.toml --list` (file in `synthetic_LAI_Ks/`).

## D. Rain through the irrigation file (withIrr sources, `hyp7_withIrr`)

Needs the pyCATHY branch `feat/withIrr-on-main` (use a separate environment if the other runs use `main`).

```bash
pip install "git+https://github.com/BenjMy/pycathy_wrapper@feat/withIrr-on-main"
cd lib
python hyp7_withIrr.py --dry-run
python hyp7_withIrr.py
```
Earlier synthetic test: B (withIrr) vs A (net forcing). Result (TO-DO log, 2026-11-15): B reproduces A, so it does not remove the ETa artefact.

## E. Float and LAI-driven SCF (CATHY_SCF_LAI sources, `hyp8_SCF_fixed`, `hyp9_SCF_lai`)

Works with pyCATHY `main`. The sources are downloaded at a fixed commit for each run.

```bash
cd lib
python run_all_hypotheses.py --only hyp8_SCF_fixed hyp9_SCF_lai --dry-run
python run_all_hypotheses.py --only hyp8_SCF_fixed hyp9_SCF_lai
```
A run is stable if every month finishes without missing values and `mb_error_pct` in `monthly_stats.csv` stays near 0.
Compare SCF runs on the raw `ACT. ETRA`, or on `ACT. ETRA_patched` if they were made with `--eta-net-neg-mode gross` (the default). With `etp`, the patched column equals ETp whenever ETp > rain and cannot separate the runs.
