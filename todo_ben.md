- [x] where is the ETp time serie input data located? and why its not defined in the config file?
  → `lib/data_paths.toml` [forcing] `dir` + `etp_csv` (ETP_CSV_PATH in pipeline_config.py)
- [x] add a Ks with 2 layers scenarii for the real data (Agramon)
  → `--permx-bottom` / `--ks-layer-depth`, hyp1_layers_Ks 2L variants  
- [x] write a more generic config file where all the input data path are defined and import it from the pipeline... 
  → `lib/data_paths.toml` (+ `AGRAMON_DATA_CONFIG` for another site)
The idea is is to make it more generic to welcome new data that are not agramon catchements
- [x] the scenario_1_plot3_outlet-closed_bottom-closed_spinup-on0c_pmin-m15_ic-wt_forcing-etpts-wet-fid2 shows wrong monthly LAI in veg_map_2016_monthly
  → LAI thresholds were [1, 1.5, 2, 2.5] but Agramon LAI is ~0.1-0.7: every cell was class 1 every month. Now [0.25, 0.35, 0.45, 0.55] (`--lai-thresholds`); old runs must be rerun (2026-12-18)
- [x] integrate plot_fig8_ETa_ETp_vs_psi into the pipeline or an existing plot file
  → `plot_eta.plot_fig8` (Fig 7k of plot_run_results.py)
- [x] improve python run_paper_scenarios.py. I want it to test different hypotheses. Create a python file for each and then a run_all_hypotheses.py file that call each of them. 
  - hyp1_layers_Ks.py would test different layers configurations (1L, 2L, various Ks way handling etc ..)
  - hyp2_LAI_SCF.py would test different CATHY version (with/without LAI SCF and PMIN values -15/-150/-1e35) 
  - hyp3_ic.py would test different configureation of ic (depth of water table)
  - hyp4_SW.py would test different ETp inputs (from wet ShuterWallace to dry SW)
  - with/without spinup... etc 
  Each must create a single folder with all the run inside 
  refactors plotters accordindly so you plot interpret for each hyp to test. 
  ideally run_all_hypotheses.py must contains a dry-run call so I can visualise quickly the runs 
  ideally run_all_hypotheses.py must also call the plotters too 
  
  each files hyp* must contains the validation steps versus EB data (.netcdf). See for instance analysis_eta_vs_eb.py
  
  update the readme accordindly 
  → hyp1..hyp5 + run_all_hypotheses.py (--dry-run, validation vs EO-EB, plots); hyp5_nofire = burned vs no-fire
  
  you can still based all the studies/scenarii on the .toml (thus improve/complete it)
  
- [x] remove batch_run_20261116_144740_plot3_pmin-50--1e35_outlet-both_bottom-both_spinup-off_ic-both.log writting
- [x] remove to_run_paper.md (deprecated)

- [x] improve lib filenames nomenclature for readability.
  → role prefixes run_ / pipeline_ / runs_ / hyp_ / plot_ / analysis_; old names kept as shims (2026-12-18, see CHANGELOG)

## Next (proposed 2026-12-18)
- [ ] rerun every Agramon study with the new LAI thresholds (earlier runs had all cells in class 1)
- [ ] run hyp5_nofire (burned vs same hillslope, no fire) and decide recovery_tol / recovery_sustain
- [ ] no-fire basins (data/control_catchments_nofire): pick one, get DEM + monthly S2 LAI + ETp, then run it as a real control
- [ ] fix the 2 pre-existing smoke-test failures (test_run_pipeline_split: run_pipeline 47 lines > 40; test_agramon_log)
