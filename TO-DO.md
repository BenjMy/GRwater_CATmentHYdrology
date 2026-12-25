# TO-DO.md — Post-fire hydrology with CATHY (Agramon / GRwater)

Science, experimental design and task tracker. Code structure, CLI and refactoring status live in `REFACTORING.md` (single companion file; `README_paper.md` has been merged into these two files).

Legend: ✅ done · 🟡 partly done / needs checking · ⬜ not started · 🐞 known bug · ❓ decision needed



---


- [ ] Add a manifest file to sumum run exectuvtion summary
- [ ] Refactor path to project: example: /home/ben/Nextcloud/BenCSIC/Codes/Tech4agro_org/GRwater_CATmentHYdrology/data/Agramon_SShydro/hypotheses/hyp1_layers_Ks/prj/scenario_1_plot3_outlet-closed_bottom-closed_spinup-off_pmin-m50_ic-pressure_forcing-etpts-wet-fid2/my_cathy_prj/
use prj/my_cathy_prj bettwer or remove them ...

---

## 0. Context and rules for AI sessions

New methodological CATHY improvement and scientific questions from real post-fire affected field sites.

```
root_lib_folder = /home/ben/Nextcloud/BenCSIC/Codes/Tech4agro_org/GRwater_CATmentHYdrology/lib/
root_synthetic_Ks_folder = <root_lib_folder>/synthetic_LAI_Ks/
```

**Rules**
- Use geoutils (`uCATHY`, `uET`) and CATHY modules as much as possible. Ask for geoUtils files whenever needed.
- Clone the repo on branch `refactor-agramon-modules` (procedure in `REFACTORING.md` §0).
- Commits / pushes / patches / bundles are allowed, with **BenjMy as author**.
- The task list below can be reordered, renamed or improved.
- Keep track of what has been done (see the log in §9) for future AI requests.
- The repository may be refactored freely (file renames for readability, new folder structure).

**Repositories**

| Repository | Role |
|---|---|
| [BenjMy/pycathy_wrapper](https://github.com/BenjMy/pycathy_wrapper) | `pyCATHY` Python wrapper to build, run and post-process CATHY models |
| [CATHY-Org/CATHY_SCF_LAI](https://github.com/CATHY-Org/CATHY_SCF_LAI) | CATHY source with SCF / LAI (new version tested in the paper) |
| [CATHY-Org/CATHY_src_WithIrrigation](https://github.com/CATHY-Org/CATHY_src_WithIrrigation) | CATHY source with irrigation (`withIrr`), for the rain-via-irrigation-map trick (§5.2) |
| [BenjMy/GRwater_CATmentHYdrology](https://github.com/BenjMy/GRwater_CATmentHYdrology) | Project repo (catchment hydrology codes) |
| [CATHY-Org](https://github.com/CATHY-Org/) | Other CATHY repos of interest |

`pycathy_wrapper` and `GRwater_CATmentHYdrology` can be cloned into the working environment to ease testing (running the pipeline, reproducing bugs, testing the `withIrr` forcing).

---

## 1. Purpose of the paper

Two intertwined goals.

**Methodological.** Test a new CATHY version (via `pyCATHY`) better suited to semi-arid conditions, by adding a **time-varying LAI** to root-water-uptake / ET partitioning.
- Standard CATHY has no LAI. Vegetation enters only through the soil cover fraction **SCF**, which is binary:
  - `SCF = 0`: **ψmin threshold** approach. ETa limited by `PMIN`; the surface BC switches between atmosphere-controlled and soil-limited. Appropriate for sparse/arid cover where bare-soil evaporation matters.
  - `SCF = 1`: **Feddes** root-water-uptake. ET is essentially all transpiration.
- Camporese et al. (2014) suggest `SCF = 0` can be realistic for semi-arid systems too.
- Here, monthly LAI maps (from Earth-Observation biophysical studies, not a model) drive a vegetation-class map. Each class has its own root depth (`ZROOT`) and Feddes parameters, so the canopy can change through time (burn, recovery).

**Scientific.** Apply the model to pre- and post-fire surface/subsurface hydrology at Agramon.
- Compare a **burned catchment** with a nearby **intact (control) catchment**.
- Quantify the **rate of hydrological recovery** (LAI → ET → soil moisture).
- Quantify **water redistribution** after the fire: runoff/streamflow vs infiltration vs recharge.
- Fire date: **2020-07-01** (confirmed; `FIRE_DATE` in `plot_results_shared.py`). Geophysical data (ERT lines + EM) were collected after the fire and used to infer **bedrock/regolith depth**, which constrains the model domain. Erosion may have changed it between fire and survey, and the inversion did not work very well.

**Post-fire Ks scenarios.** Fire changes soil hydraulic conductivity (water repellency, crusting, sealing), which controls infiltration vs runoff. Rather than assuming one value, post-fire Ks is varied in scenarios built from literature changes (§5.3).

**Additional sensitivity.** Run with different ETp inputs (`ET_0_wet` vs `ET_0_dry`, from the SW wet/dry bounds) to show that the right ETp input matters for CATHY.

---

## 2. Experimental design

### 2.1 Catchments
| Role | `--dem-plot` (fid_1) | Status |
|---|---|---|
| Burned | all current values (runs mainly use 3, a few 2 and 1) | ✅ all current catchments are burned |
| Intact / control (nearby) | **to be extracted** (hydrological delineation) | ⬜ |

The control catchment is not one of the existing `fid_1` plots: delineate it from the DEM, then add it as a new DEM/plot input with its own LAI, ETp and rain forcing.

### 2.2 Scenario axes
- **ET partitioning:** `SCF ∈ {0, 1}` × `PMIN ∈ {−15, −50, −150, −1e34/−1e35}` × Feddes `PCANA`
- **Root depth:** baseline `0.1 0.3 1.0 1.5 2.5`; deeper `0.3 0.6 2.0 3.0 5.0` (most recent runs); uniform `2.5`
- **Ks (`PERMX`):** `1e-6, 1e-4, 6e-4, 1e-3` m/s
- **Post-fire Ks change:** Ks of the burned catchment changed relative to pre-fire/control value, magnitudes from the literature. Coded in `lib/ks_fire_utils.py` (§5.3) but **not yet wired** into the main script, where `--permx` is one constant for the whole run.
- **BCs:** outlet and bottom ∈ {closed, free}
- **IC:** water table vs uniform pressure head (`−100 m` in latest runs)
- **Spin-up:** off vs 3 cycles
- **ETp input:** satellite ETp vs `ET_0_wet` vs `ET_0_dry` (`--forcing etp_ts`)

### 2.3 Recipe marked "Good one" (formerly in `to_run_paper.md`, file removed)
```bash
KS_VALUES=(1e-4 6e-4 1e-3)
ZROOT_SETS=("0.3 0.6 2.0 3.0 5.0")
./run_scenarii_withETp_withLAI_ALL.sh \
    --dem-plot 3 --pmin -50 -1e35 \
    --outlet both --bottom both --ic both --ic-pressure-head -100 \
    --permx "${KS_VALUES}" --zroot-factors ${ZROOT_SETS}
```
> `--permx "${KS_VALUES}"` expands an array to its **first element only** (runs only `1e-4`). Use `for ks in "${KS_VALUES[@]}"` as in the first blocks of the old recipe file.

### 2.4 Validation strategy
- **Agramon:** no measured ET or discharge. Check is **CATHY water-balance ETa vs energy-balance ETa (pyTSEB)**, implemented in `analysis_eta_vs_eb.py` (monthly, annual, spatial, per-LAI-zone, bias). EB ETa is a model product, so agreement means *consistency*, not proof. Wet/dry matching rule: wet run vs wet reference, dry run vs dry reference.
- **Independence caveat:** EO biophysical LAI drives CATHY and is also an input to the EB estimate, so the two ETa products are not fully independent. Acknowledge in the paper.
- **Czech Republic deforested forest (possible):** candidate for validating the procedure after canopy removal. ⬜ Not confirmed: not water-limited, so it tests the energy-limited regime, not the semi-arid behaviour (SCF/ψmin) that motivates the study.
- **Ultimately** all scenarios should be validated with ETa from an EC tower where one exists (test_validation_tomas).

---

## 3. Task list by study

### 3.1 Synthetic Ks fire study (`lib/synthetic_LAI_Ks/synthetic_ksfire_LAI.py`)
- [x] 🟡 Spin-up as the Agramon runs: `scenario.py` default 3 cycles of 2017 with pre-fire LAI/Ks, root suffix `_spinup`; `control_2L_nospinup` / `lai_2L_nospinup` as cold-start checks. Helpers tested on a fake simu only (no pyCATHY in the session). **Run** `python scenario.py --wet --only default spinup` and check `outputs/spinup_diagnostic.csv` flattens across cycles
- [x] ✅ Results relocated outside `lib/`: default root `<repo>/results/synthetic_LAI_Ks[_wet][_quick]` (override `$SYNTH_KS_ROOT` / `--root`); committed runs moved there
- [x] ✅ `_comparison`: new `fig_cmp_atmospheric.png` (rain, ETp, cumulative balance, LAI)
- [x] ✅ README: hypotheses table per scenario + daily-forcing caveat (to review scientifically)
- [x] ✅ `fig_cmp_ks_response` dropped
- [x] ✅ `fig_cmp_delta_vs_control`: rain (bars) and ETp (dotted) on twin axes of the monthly-difference subplots
- [x] ✅ H1/H2 relabelled `Jan–Jun` / `Jul–Dec` + before/after fire (CSV keys unchanged)
- [x] ✅ LAI panel in all `_comparison` figures (half-year mean LAI in `fig_cmp_periods`); per-run hydro figure already had it
- [x] 🟡 `--wet` IC now hydrostatic, water table 2.5 m below surface (`--ic-wt-depth`), was uniform −1 m (saturated column). **Rerun the wet batch to check**; mesh is 3 m deep so "2 m" is ~1.7 m (labelled)
- [x] 🟡 Diagnosed: cumulative ETa ≈ cumulative ETp (hundreds of mm) hides Δ of a few mm; added a cumulative-Δ row. In the committed dry runs ETa == ETp every month (Δ = 0), now flagged by a NOTE. Not verified on the wet runs (not in the repo)
- [x] 🟡 `scenario.py --quick` (`--n 5`, root suffix `_quick`); not run end-to-end here (no pyCATHY in the session)
- [x] 🟡 Different DEM slopes: `--slope` (single run) / `scenario.py --slope` (own root per slope); not run end-to-end (no pyCATHY). Check terrain-following mesh and the water-table IC on a slope, then run 0 / 5 / 15 % and compare with `synthetic_ksfire_analysis.py --slopes <roots>` (`fig_cmp_slopes.png`, tested on mock roots only)

### 3.2 `test_validation_tomas` (validation site, `lib/test_validation_tomas/`)
State: **waiting for actual ETa data from Hector** (existing data do not cover the right area). Inputs from the EB model are `.nc` (or `.csv` if a homogeneous spatial time series).
- [ ] Quick smoke-test files
- [ ] Report `.md` with hypotheses tested
- [ ] Plots showing validation against EC-tower ETa (if not already existing)

### 3.3 Agramon (real field site, `lib/`)
Test: Ks-vs-LAI scenarios (as in the synthetic case); CATHY code versions (withLAI vs classic, different Fortran sources); ETp inputs (computed from SW, wet/dry). Validate with EB-model ETa (pyTSEB).
- [x] 🟡 Ks-vs-LAI scenarios as in the synthetic case: `hyp6_ks_fire` (controls 1L/2L, lai, time avg/fast/slow, burn severity; spin-up on). Not run with CATHY yet: `python run_all_hypotheses.py --only hyp6_ks_fire`. Thomas 2021 absolute Ks (5-88 mm/hr) not used on Agramon (Ks 6e-4 m/s); only their recovery rates
- [x] ✅ `to_run_paper.md` → `lib/paper_scenarios.toml` + `lib/run_paper_scenarios.py` (`--list`, `--only`, `--dry-run`; loops expand every Ks value, fixes the `"${KS_VALUES}"` bug). Not yet run against the real shell runner; dry-run checked, still to compare with the commands you ran
- [ ] Plots showing validation (if not already existing)
- [ ] New nearby **control** subcatchment unaffected by fire; compare ETa/recharge with the affected ones
- [x] ✅ Quick smoke test of the pure helpers: `lib/test/test_smoke_agramon.py` (LAI→class, SCF, ETa floor, folder names, Ks maths; no pyCATHY/data). A pipeline-level smoke run still needs pyCATHY
- [ ] Report `.md` with hypotheses tested

### 3.4 Input data format (EB model; inspected with `inspect-nc` in `geoUtils/data_tests/agramon`)
| File | Content | Grid |
|---|---|---|
| `agramon_ERA5.nc` | ERA5 hourly (wind, T, dewpoint, precip, pressure, SW/LW down, …), 2015-12 → 2026-01 | 8×8 |
| `agramon_daily-meteo.nc` | daily ETr, Tmin/Tmax, SW-IN, EA, WS, PA, TP, 2016 → 2025 (3653 steps) | 13×13 |
| `agramon_dms.nc`, `agramon_dms-corr.nc` | LST (4000 steps) | 147×126 |
| `agramon_lcd-l2a.nc` | S2 bands B2–B7 + LST (313 steps) | 147×126 |
| `agramon_s2-l2a.nc` | S2 (1391 steps); `inspect-nc` fails on it (`isfinite` TypeError, non-numeric dtype) | 147×126 |
| `agramon_s2-lr.nc`, `agramon_s2-squared.nc` | S2, same TypeError | 33×33 |
| `agramon_s3-meteo.nc` | satellite-overpass TA, EA, WS, PA, AOT, TCWV, PAR/NIR direct+diffuse, LW-IN | 13×13 |
| `agramon_s3.nc` | S3 LST, VZA, SZA | 33×33 |

Note: some variables lack units/names (`TP-DD`, `LW-IN`, `VZA`, `SZA`); the dms LST files report `valid=-1` (check the NaN/fill handling).

---

## 4. Analyses still to define (scientific questions)
- **Recovery rate:** time for LAI, ETa/ETp and soil moisture in the burned catchment to return to the control level.
- **Water redistribution** (burned vs control, by year): ETa, recharge (bottom flux / ΔS), outlet hydrograph, infiltration/runoff partition.
- **Root depth** (proxy for rooting recovery) and **Ks** (post-fire repellency/crusting via the Ks scenarios, cf. Thomas et al. 2021: Ks and LAI).
- **`hmin`** (surface-routing threshold; ponding vs saturation, roughness/microtopography) as a possible improvement (notes from the removed `to_run_paper.md`).

---

## 5. Method design notes

### 5.1 Scientific caveats (CATHY developer discussion, noted in the removed `to_run_paper.md`)
- **ETa never reaching 0** in published plots: in the earlier paper, simulated ETa was interpolated in time to compare with measured ETa. Don't expect ETa → 0 in raw CATHY output; compare like with like.
- **SCF:** designed as 0 (PMIN) or 1 (Feddes). Intermediate values never properly tested and may cause numerical errors; treat `0 < SCF < 1` as experimental, not for main results.
- ψmin alone cannot split ETa into soil evaporation vs plant transpiration (lumped surface flux).
- **Net-forcing formulation** (rain − ETp as one flux) makes ETa collapse to 0 on rain ≥ ETp days. Handled by the artefact floor for now; document in the methods. The `withIrr` approach (§5.2) would remove the cause.

### 5.2 Planned improvement: separate rain from ETp (withIrr trick)
**Problem.** Currently `netValue = rain − ETp` is passed as one atmospheric flux (`HSPATM=1`, `IETO=1`). CATHY cannot tell net infiltration from ET happening at the same time, so where rain ≥ ETp the reported `ACT. ETRA` collapses to 0. Currently patched after the fact by the **ETa artefact floor** (`apply_eta_artefact_floor`, column `ACT. ETRA_patched`), which floors ETa at ETp where ETa ≈ 0 and rain ≥ ETp. It is a post-processing patch, not a fix.

**Idea.** Use the **`withIrr` pyCATHY wrapper**: rain through the **irrigation map file** (surface water source), ATMBC carrying **ETp only**. Rain is no longer netted against ETp, so CATHY computes ETa against the full ETp daily and the artefact (and the patch) should disappear.

**Finding (2026-11-15, read from `CATHY_src_WithIrrigation/code/atmone.f` + `IRR_CBLOCK.H`).** In that build irrigation is **not** a separate surface source: at each step `ATMPOT(I) = ATMPOT(I) + IRR_NNOD(I)*ARENOD(I)` is applied (only where `SW(I) < IRR_SW`) to the *same* nodal atmospheric array that carries the BC input, before the rainfall/ET partitioning and BC switching. So `ATMBC = -ETp` plus rain via the irrigation file gives the same net `ATMPOT` as `rain - ETp` today, and the reported `ACT. ETRA` should collapse in the same way. Consequences: (1) the trick probably does **not** remove the artefact; (2) irrigation input is a raster map with piecewise-constant rates in L/T read from unit IINDEM12 (`IRR_FLAG`, `IRR_SW`, `IRR_HT`, `IRR_HS`) and only works in DEM-input mode; pyCATHY `feat/withIrr-on-main` (fe65897) has the writer: `CATHY.update_irrigation_map(times, rates[m/s, row 0 = north], irr_sw, irr_flag)` + `pyCATHY/irrigation.py` (not yet merged to main). Not yet confirmed by a run (only `atmone.f` read; `atmnxt.f` / `atmbak.f` and the ETRA bookkeeping not checked). **Decision for the author:** run the A/B anyway (writer exists on `feat/withIrr-on-main`), or drop §5.2 and keep the floor, documenting it in the methods.

**To verify:**
- units and time-stepping of the irrigation map file vs the ATMBC time axis (rain is daily, m/s per surface node);
- that irrigation-type rain behaves like rainfall (infiltration, ponding, runoff, ψmin/Feddes switching) and is treated the same in water-balance outputs (recharge, hydrograph stay comparable);
- that the monthly loop (`subset_atmbc_for_month`) works with the irrigation file split per month;
- **A/B test:** same scenario with net forcing + artefact floor vs withIrr rain forcing; compare ETa (vs EB ETa), recharge and outlet flow to quantify the bias of the patch.

**Impact:** if it works, drop the floor (or keep it only as comparison); simpler methods text. Matters most for the semi-arid ETa/ETp-vs-ψ analysis. Code-side tasks: `REFACTORING.md` 3.2.

### 5.3 Post-fire Ks: literature and existing code (`lib/ks_fire_utils.py`)
**Reference.** Thomas et al. (2021), *JGR: Earth Surface* 126, e2021JF006091 (verify full author list and title before citing). Builds on Ebel & Martin (2017), *Hydrol. Processes* 31(21):3682-3696 (logistic Ks recovery with time since fire); uses burned:unburned Ks ratio 0.37 from Ebel & Moody (2020). Atchley et al. (2018), *Vadose Zone J.* 17(1) is the basis of the burn-severity mode.

| Mode | Idea | Source |
|---|---|---|
| `time` | Ks recovers logistically with time since fire (`ks_recovery_time_based`) | Thomas 2021 Eq. 9; Ebel & Martin 2017 |
| `lai` | Ks linearly rescaled from observed monthly LAI between post-fire minimum and recovered maximum (`ks_from_lai_linear`) | Thomas 2021 Eq. 11 |
| `burn_severity` | One static Ks reduction scaled by dNBR (**placeholder** dNBR→Ks relation, to be replaced by a calibrated one) | Atchley 2018 |

Presets (Thomas 2021 Table 1, 2016 Fish Fire, loamy sand, mm/hr): `upper_bound`, `median`, `lower_bound`, `overall_average`. Satellite-LAI anchors: 16.2 mm/hr (post-fire min), 43.8 mm/hr (unburned, Rosetta loamy sand). Values are m/s internally.

**Caveats for Agramon.** Presets come from another site/soil (San Gabriel Mountains), so they are literature scenarios, not calibrated. The `lai` mode fits best (observed monthly LAI already loaded) but `lai_ll`/`lai_ul` must come from the Agramon LAI record. Atchley et al. reduced Ks only in the top 2 cm, whereas `--permx` overrides Ks for every soil zone: decide whether Ks should apply to the surface layer only.

---

### 5.4 Planned: systematic soil and root properties in the mesh `.vtk` (pyCATHY)
**Goal.** The mesh `.vtk` should carry, as named arrays, every property that drives a run, so
it can be inspected in ParaView/pyvista, checked against the CATHY input files, and compared
between scenarios (burned vs control, Ks scenarios):
- **Soil** per soil zone / cell: `PERMX`, `PERMY`, `PERMZ` (Ks, incl. post-fire Ks per month, §5.3), porosity, van Genuchten parameters (`VGN`, `VGRMC`, `VGPSAT`), specific storage, soil zone id.
- **Roots / vegetation**: vegetation class, `ZROOT` (root depth, from the LAI-class factors), Feddes parameters (`PCANA`, `PCREF`, `PCWLT`, `PZ`, `OMGC`), LAI of the month, and a root-density / root-fraction profile over depth.
- Existing initial-condition fields (`ic`, ψ) keep working through the same mechanism.

**Current state.** A part of this exists in `pyCATHY` through the initial condition: `update_ic`
calls `map_prop2mesh()`, which maps an array onto the cached mesh (`mesh_pv_attributes`). It is
not systematic (only IC, no common interface for soil and root properties), not well written
(known bugs: `~isinstance(...)` instead of `not isinstance(...)`, so per-node arrays are
broadcast as scalars; the cached mesh goes stale when the preprocessor changes the grid size,
giving "'ic' has length N but the mesh has M points"), and the main script works around it
(`create_mesh_vtk()` is called again after the first preprocessor run).

**To do (rewrite properly, in `pyCATHY` first, then use it from the Agramon and synthetic scripts).**
- One explicit API: `mesh.set_property(name, values, location="point"|"cell")`, with checks of
  size and location against the **current** mesh, and a clear error instead of silent broadcasting.
- Derive the property arrays from the same tables used to write the CATHY inputs (soil table,
  vegetation map, Feddes table) so the `.vtk` and the inputs cannot disagree.
- No stale cache: invalidate and rebuild the mesh whenever the grid changes (after the
  preprocessor), instead of a manual refresh in the main script.
- Time-varying properties (LAI, `ZROOT`, post-fire Ks): update the arrays monthly and write
  one `.vtk` per month (or a time series) for the figures.
- Tests: unit tests for the size/location checks and a round trip (write → read → equal) on a small synthetic mesh.
- Decide where the code lives (`pycathy_wrapper` or `lib/agramon_mesh_props.py` as a first step) and how it relates to the open `map_prop2mesh` fixes (§6, Model / science).

## 6. Paper progress tracker

### Model / science
- [x] ✅ Monthly LAI → vegetation class → root depth / soil table loop; fixed 5 classes
- [x] ✅ SCF, ψmin switch, Feddes parameters, root-depth factors, Ks/anisotropy overrides
- [x] ✅ Outlet/bottom flux BCs, IC modes, spin-up cycles
- [x] ✅ Three forcing modes (`era5` deprecated, `etp`, `etp_ts` wet/dry)
- [x] ✅ ETa net-forcing artefact floor (temporary patch)
- [ ] 🟡 Run `hyp8_SCF_fixed` and `hyp9_SCF_lai` on Agramon (float SCF, CATHY_SCF_LAI sources). The hyp2 runs at SCF 0 report ETa = 0 because the default sources write transpiration only
- [ ] 🟡 Run `hyp7_withIrr` on Agramon (unmodified withIrr, Ben's choice 2026-12-21; 90-day synthetic test gave the same ETa as the net forcing, 224.9 mm). Rain via irrigation file with `withIrr` + A/B test (§5.2): source reading suggests it will NOT separate rain from ETp (irrigation is added to the same `ATMPOT`); see the finding in §5.2, decision needed
- [x] ✅ Self-describing scenario folders, skip-if-done, markdown + CSV run logs, batch runner
- [x] ✅ Comparison against EO-EB ETa and treatments CSV; `etp_output.nc` + Camporese Fig. 8
- [x] ✅ Post-fire Ks equations and presets in `ks_fire_utils.py`
- [ ] 🟡 `ks_fire_utils` wired into the main script (`pipeline_ks.py`, opt-in `--ks-fire-mode`; unburned Ks before the fire; all zones). `run_batch.py` (formerly the shell runner) forwards `--ks-fire-*` and its skip-if-done check uses a new `ks_fire` log column (mock-log test only). Still to do: define the Ks scenario list (preset × mode, add to `paper_scenarios.toml`), run it. Presets come from another site (§5.3)
- [ ] ⬜ Replace placeholder dNBR→Ks relation if burn-severity mode is used
- [ ] 🟡 `pyCATHY` wrapper fixes for BCs (`update_nansfdirbc`, `update_nansfneubc`, `update_sfbc`): in progress
- [ ] 🟡 Validate `pyCATHY` fixes for the `map_prop2mesh` bug and the stale `mesh_pv_attributes` cache (both fixes are already in the code: `np.isscalar` check, `_mesh_is_stale()`/`_mesh_dirty` and the nnod3 guard; still to confirm on a real run with `--mesh-props`)
- [ ] 🟡 Fill the mesh `.vtk` systematically with soil and root properties; rewrite the existing IC-based mapping properly (§5.4): pycathy_wrapper branch `mesh-vtk-properties` has `mesh_properties.py` + `map_soil_root_to_mesh(origin=...)` (tests pass on a synthetic mesh); **check on a real run** (map row order `origin`, Feddes table layout), xarray `(layer, y, x)` view done (`mesh_to_xarray` / `xarray_to_mesh`, `simu.mesh_as_xarray()`, exact round trip tested); making it the *master* (properties authored in xarray, `.vtk` derived) is the remaining step
- [ ] 🟡 Hydrological recovery metrics (§4): `lib/analysis_recovery.py` (ratio to control, recovery time with tolerance + sustain, deficit, per-variable table; tested on synthetic series). To decide: `tol` (0.1?), `sustain` (3?), which variables, and run it on real burned/control outputs once the control catchment exists (hook already in the hypothesis studies: set `[validation] control_sim_dir` in `hypotheses.toml`)

### Simulations (confirm which are completed and checked)
- [ ] 🟡 Burned, baseline: `SCF=1`, `PMIN=−1e34`, closed, `Ks=1e-4`, both root-depth sets
- [ ] 🟡 `PMIN` sweep (−15, −50, −150, −1e34/−1e35)
- [ ] 🟡 `SCF=0` vs `SCF=1`
- [ ] 🟡 Ks sweep (1e-6 … 1e-3)
- [ ] 🟡 Open vs closed BCs, `ic both`, `ic-pressure-head −100`
- [ ] 🟡 Spin-up (3 cycles) vs none
- [ ] ⬜ **Extract the control catchment** (DEM delineation), then run the selected configuration on it
- [ ] ⬜ Control catchment simulations
- [ ] ⬜ Post-fire Ks scenarios (burned, several reductions) vs control
- [ ] ⬜ ETp sensitivity: `etp_ts` wet vs dry vs satellite ETp, vs EO-EB and CSV ET
- [ ] ⬜ Freeze the final "paper" configuration and rerun on both catchments

### Validation
- [x] ✅ Tooling for CATHY WB ETa vs EB (pyTSEB) ETa (`analysis_eta_vs_eb.py`)
- [ ] 🟡 Run for final burned and control scenarios; summarise skill (RMSE, bias, r)
- [ ] ⬜ Decide on the Czech Republic deforested site

### Geophysics
- [ ] 🟡 ERT/EM inversion for bedrock depth (ran, did not work very well)
- [ ] ⬜ Decide how bedrock depth enters the mesh (flat vs variable bottom)
- [ ] ⬜ Discuss post-fire erosion (add the survey date; time between 2020-07-01 and survey)

### Paper
- [ ] ⬜ Methods text (LAI → ET partitioning, Feddes/ψmin/SCF)
- [ ] ⬜ Result figures (burned vs control: ETa, sw, ψ, recharge, runoff)
- [ ] ⬜ Discussion: SCF 0 vs 1 in semi-arid conditions, ETp sensitivity
- [ ] ⬜ Write-up

---

## 7. Outputs and figures available
- **Hydrology at reference nodes:** ψ, sw, ETa, ETp, rain, LAI stacks, with fire-year, fire-month and weekly zooms (`plot_hydro_xr*`, `plot_et_sw_xr*`, `plot_et_sw_lai_xr*`, `plot_lai_et_sw_psi_ratio_xr`).
- **Water balance:** hydrograph, recharge (bar / xarray), catchment ET.
- **LAI diagnostics:** monthly by year, spatial maps, annual histogram/mean/median. **Vegetation maps:** history, yearly, GIFs.
- **ETa evaluation** (`analysis_eta_vs_eb.py`): EO-EB vs WB (monthly-by-year, annual, scatter, spatial maps); same by LAI zone (terciles of pre-fire LAI) with annual bias; for `etp_ts` runs, WB ETa vs treatments CSV (real ET, `ET_0_dry`, `ET_0_wet`) with RMSE/bias/r.
- **Camporese et al. (2014) Fig. 8:** ETa/ETp vs shallow ψ by scenario and location (now `plot_eta.plot_fig8`, run by `plot_run_results.py` as Fig 7k; needs `etp_output.nc`, so older runs need a rerun).
- Fire date marked on figures (`FIRE_DATE = 2020-07-01`).

---

## 8. Open questions
- **Timing:** fire is 2020-07-01. The earlier "12 years after the fire" for the geophysical survey does not fit; state the real survey date.
- **Stationary ψ at the outlet during spin-up:** physically expected? Unknown. No permanent river at the outlet, which favours an outlet that is not a perennial source/sink. Test closed vs free outlet (outlet ψ and flow).
- **BC set (open vs closed domain):** not settled. For **recharge**, start from a water-table IC (`--ic wt`); the water table is thought to be deep. Check the water-table depth value and whether a closed bottom is consistent with a bedrock-limited domain (bedrock inversion uncertain).
- **Counter-intuitive result:** why is pre-fire sw at mid-hillslope/outlet higher than post-fire when only LAI/`ZROOT` change? Less vegetation should leave more water. Needs diagnosis.
- How to delineate the control catchment, and are its soil, geology and aspect comparable?
- Which Ks scenarios (preset, mode) are representative for Agramon soils?
- Is the Czech deforested site worth including?
- How independent are CATHY ETa and pyTSEB ETa given the shared EO LAI?
- ❓ Defaults to document (CLI, shell, `ZROOT_FACTORS`): see `REFACTORING.md` 2.8.

---

## 9. Log of what has been done (for future AI requests)
- Refactoring Phase 1–2 partly done on branch `refactor-agramon-modules`: details and checks in `REFACTORING.md`.
- `README_paper.md` merged into this file and `REFACTORING.md` (2026-11-13); keep only these two files.
- 2026-11-14: new task added by the author: systematic soil and root properties in the mesh `.vtk`, rewrite of the existing `update_ic`/`map_prop2mesh` mapping (§5.4). Not started.
- 2026-11-14: REFACTORING 2.9 done: `BCConfig` (outlet/bottom flux, IC mode) and `Forcing` (shapes/units documented and checked in `__post_init__`); `AtmbcSetup` now wraps `Forcing`, old attributes kept as properties. Smoke test extended; not run end-to-end.
- 2026-11-14: §5.4 first step in pycathy_wrapper, branch `mesh-vtk-properties` (9f2a61c): new `pyCATHY/mesh_properties.py` (`set_mesh_property`, checked point/cell/field, rejects NaN), `update_mesh_vtk`/`map_prop2mesh` now write real point data instead of `field_data`; 4 pytest tests. Still to do: soil/root arrays from the CATHY tables, monthly .vtk, drop the stale-cache path.
- 2026-11-14: §5.4 step 2: pycathy_wrapper `mesh-vtk-properties` (917f8dc) adds `add_soil_properties`/`add_root_properties` (ZROOT, root_zone, Feddes root_beta), `interpolate_to_points` (ERT) and `simu.map_soil_root_to_mesh()`. Agramon: opt-in `--mesh-props` writes them monthly to `./mesh_props/*.vtk` (skips with a message on an old pyCATHY). Next: xarray (layer, y, x) master + node mapping; check on a real run.
- 2026-11-14: REFACTORING 2.2: monthly loop + final outputs extracted from `run_pipeline` into `run_monthly_loop` (verbatim, AST-checked); test_run_pipeline_split added.
- 2026-11-14: REFACTORING 2.2: `configure_model` + `ModelSetup` extracted (verbatim); `run_pipeline` is now setup_inputs → setup_mesh_and_dem → build_atmbc → configure_model → run_monthly_loop. Remaining: split the loop body per month step.
- 2026-11-14: REFACTORING 2.2: SW/ET/recharge/hgraph readers (12.9-12.11a) moved to `lib/pipeline_monthly.py` (verbatim; only `args.save_monthly`/`fm.use_etp`/`args.eta_net_neg_mode` became parameters). Tests added.
- 2026-11-14: REFACTORING 2.2: PSI reader (12.8) and `report_month_stats` (12.12b) moved to `pipeline_monthly.py` (AST-checked); dead commented-out PSI block dropped. Remaining: 12.1-12.5 soil/LAI prep.
- 2026-11-14: REFACTORING 2.2: `prepare_month_vegetation`, `month_forcing_indices`, `plot_month_forcing` moved to `pipeline_monthly.py` (AST-checked). Left in the loop: 12.6 (mutates n_surf/ETp_nodes/rain_nodes) and 12.11c.
- 2026-11-14: REFACTORING 2.10 done: `pipeline_log.py`; prints in agramon_* + main script converted to `log.*` (stdout output unchanged by default, warnings/errors now real levels); new `--log-level` / `--log-file`.
- 2026-11-14: §5.4: `map_soil_root_to_mesh` got an explicit `origin` (map row order; default 'upper' = CATHY files) because the Agramon rasters use 'lower' in `build_mesh_dataset`; to check against a real run. Found that the `~isinstance` and stale-cache bugs are already fixed in pyCATHY (tracker updated).
- 2026-11-14: §4 first step: `lib/analysis_recovery.py` (burned/control ratio, recovery time, deficit, table) + test. Thresholds are placeholders for the author to choose.
- 2026-11-15: figures: new `lib/plot_hypotheses.py` (`plot_run_summary` written automatically as `run_summary.png` at the end of each run; `plot_validation_panel` with bias/RMSE/r/NSE/KGE; `plot_water_balance`; `plot_recovery_panels` burned vs control + recovery time). Tested with synthetic data only; the author asked not to run the pipeline with ERA5 forcing, so nothing was run with real data. `runs_log` now falls back to a local CSV logger when the private `geoutils` is missing.
- 2026-11-15: §5.2 withIrr: read the CATHY withIrrigation Fortran; irrigation is added to ATMPOT (the same net array), so the trick likely does not remove the ETa artefact; nothing implemented, decision requested. Also `analysis_eta_vs_eb` got Fig I (validation panel).
- 2026-11-15: pycathy_wrapper `mesh-vtk-properties`: `mesh_to_xarray`/`xarray_to_mesh` ((layer, y, x) view incl. `z`, `depth`, `node_id`; masked columns NaN) + `simu.mesh_as_xarray()`, 9 tests. REFACTORING 2.12 closed (`check_monthly_sanity` tests); `water_balance.png` written at the end of each run.
- 2026-11-15: `lib/plot_ks_scenarios.py` (`python plot_ks_scenarios.py --out ks.png`): Ks trajectories (time / lai / burn_severity) for the 4 Thomas 2021 presets vs daily-mean rain intensity. Reading: with *daily* forcing (10-40 mm/day = 0.4-1.7 mm/hr) only the `lower_bound` preset (Ks_ll 0.5 mm/hr) can ever limit infiltration; the other presets stay far above it, so Ks effects there come through redistribution/recharge, not infiltration excess. An idealised `lai` mode coincides with `time` (same logistic) - differences need a real LAI series.
- 2026-11-20: hypothesis studies: new `lib/hyp_tables.py` (annual and pre/post-fire totals of rain, ETa, recharge, runoff, flux-only closure; per-variant means merged into `summary_metrics.csv`; recovery hook behind `[validation] control_sim_dir`, dormant until the control catchment exists) + `study_report.md`; runoff in m3 unless `catchment_area_m2` is set. Tested on synthetic runs only (`test/test_hypotheses.py`); not run on real CATHY outputs. Recharge is still not scored against any reference (none available), only compared between variants.
- 2026-11-13: §3.1 implemented (see ticks); only "new study: different DEM slopes" remains. Checked: py_compile, `--smoke-test`, comparison rebuilt on committed dry runs. Not checked: full CATHY runs (`--quick`, `--wet`).

## 10. References to cite
- Camporese et al. (2014), *Adv. Water Resour.*: ψmin BC switching, ETa/ETp vs ψ (Fig. 8).
- Thomas et al. (2021), *JGR: Earth Surface* 126, e2021JF006091 (verify authors/title).
- Ebel & Martin (2017), *Hydrol. Processes* 31(21):3682-3696; Ebel & Moody (2020); Atchley et al. (2018), *Vadose Zone J.* 17(1).
- CATHY / pyCATHY documentation; Feddes root-water-uptake model.

- [x] **Merge `mesh-vtk-properties` (pycathy_wrapper) into `main`**: done 2026-11-15 on the author's request (PR #33, merge commit 5db73bc). `feat/withIrr-on-main` NOT merged (A/B test says the irrigation route is not needed for the ETa artefact; keep it only if irrigation is simulated for real).

- 2026-11-15 **A/B result (§5.2), run on the `withIrr` build** (`lib/ab_withirr/`, flat 16x16, 60 d, storm every 10 d, ETp 5 mm/d): A = `atmbc = rain - ETp`; B = `atmbc = -ETp` + rain through `irrigation_map` (IRR_SW=1.01, flag 1). Totals over the run: Atmpot-v A -23519.2 / B -23519.8; Atmact-v A 19941.7 / B 19939.9 (rel. diff < 1e-4). **B reproduces A**: the irrigation module adds to ATMPOT, so no separate ETa is reported and the net-of-rain artefact is not removed. Recommendation: drop B for the ETa question, use `--eta-net-neg-mode gross`. Caveat: `hgirrigation` cumulative columns do not match `dtcoupling` (factor ~2 on Cum.ATMPOT, ~1.4 on available IRR vs rain depth x area): basis/units not understood, only needed if irrigation is used for real.
- 2026-11-15 Figures inside the run: `run_summary.png`/`water_balance.png` refreshed every month (new Ks panel from `permx_mm_hr` in `monthly_stats.csv`); `--post-plots` runs `run_post_process.py` (Python port of the .sh, which is now a wrapper) at the end of a run. Fixed a bug of mine from 2.10: `--log-file` was declared twice (CLI crashed at parse time); the logging mirror is now `--log-to-file`; new smoke test parses the CLI. Real Agramon run still untested here (no data).
- 2026-11-15 **Bug fixed (synthetic Ks study)**: `compute_permx_for_month` in `time` mode returned `ks_ll` for pre-fire months (`ks_recovery_time_based` holds ks_ll for t<=0), so all `time_*` synthetic runs treated the whole pre-fire period as burned (e.g. median top Ks 12.9 instead of 19.5 mm/hr in Jan-Jun); `time_lower_2L` was also extremely slow (0.5 mm/hr from month 1). Now pre-fire = ks_ul; `lai`/`burn_severity`/real pipeline (`ks_for_month`) were not affected. Earlier `time_*` conclusions (3-month recovery etc.) concern post-fire months only but the pre-fire spin-up differed from the control; rerun done after the fix.
- 2026-11-15 **Synthetic run (wet forcing, 2020, 20x20, `--eta-net-neg-mode gross`; control_2L, lai_2L, burnsev_2L, time_median_2L, time_lower_2L)**: fire (LAI->0 on 2020-07-01) drops ETa/ETp 0.84 -> 0.32 in all runs (vegetation effect, identical in the control). Ks effect on top of that is small: lai_2L -2.1 mm ETa (-1.1 %) and 0 recharge; burnsev_2L -2.0 mm (static, also pre-fire); recharge is only ~4.7 mm/yr (0.8 % of 595 mm rain), so the dry/ET-dominated setup cannot show a Ks-driven infiltration/recharge response. `time_*` presets have their own unburned Ks (median 19.5, lower 5.0 mm/hr vs 43.8 in control_2L): their pre-fire deltas (lower -11 mm ETa, -2.4 mm recharge in H1) are baseline, not fire effect -> need matched controls (`--permx` = preset ks_ul). time_lower_2L shows an unexplained +7.8 mm recharge spike in Sept (68 mm rain month). Figures: `<root>/_comparison/`.
- 2026-11-15 Matched controls added to `scenario.py` (`control_ks_{avg_1L,avg_2L,median_2L,lower_2L,upper_2L}`: constant Ks = preset Ks_UL; avg ones tagged `default`). `synthetic_ksfire_analysis.matching_control` now pairs a run with the off-run of the same layers AND the same unburned Ks (`ks_unburned_mm_hr` in `run_meta.json`, written by new runs; older runs fall back to layers-only with a warning).
- 2026-11-15 **Synthetic, matched controls (same layers + unburned Ks)**: pre-fire deltas are now exactly 0 (pairing + pre-fire bug fix confirmed). Post-fire (H2 2020) vs matched control: lai_2L -2.1 mm ETa (-1.1 %), recharge 0; burnsev_2L -1.3 mm; time_median_2L -0.2 mm, recharge 0; time_lower_2L -1.4 mm ETa but **+8.0 mm recharge, all in Sept 2020** (8.13 vs 0.16 mm; same rain, ETa and soil water in both runs => mass balance does not close, probably an artefact of how recharge is read for that month, NOT a Ks effect). TODO: inspect `dtcoupling`/`hgsfdet` of time_lower_2L Sept before using recharge from that run. Conclusion for now: in this ET-dominated setup Ks effects on ETa are <= ~1 % and none on recharge.
- 2026-11-15 **September recharge artefact traced (time_lower_2L)**: the 8.1 mm is ONE daily snapshot, 2020-09-27 (the output right after the 64.2 mm storm of 26 Sep); every other day is ~0.001 mm/d. The control also spikes on that snapshot (0.136 mm/d) but 60x less. `recharge_mm` is built from instantaneous nodal fluxes (m/s) printed once per day and weighted by 86400 s, so a sub-daily wetting-front pulse crossing the monitored depth is counted as a full day (time_lower: 122 of 441 nodes > 10x median flux vs 63 in the control; mean 9.4e-8 vs 1.6e-9 m/s). It is a sampling/aliasing artefact of daily snapshots, not a Ks effect and not a bookkeeping error: soil water and ETa are identical in both runs. Do not report recharge totals from storm months. Fixes (to do): print sub-daily outputs (`TIMPRTi`) on storm days, or derive recharge from the storage balance (rain - ETa - runoff - dS), or flag days where recharge > k x median.
- 2026-11-15 `map_soil_root_to_mesh` / `mesh_as_xarray` validated on a freshly preprocessed project (8x8, 6 layers, 2 soil zones split by column): soil_zone correct along x, root_beta 1.0 / 0.52 / 0.04 / 0 with depth. Found and fixed a bug: `soil_FP["FP"]` is an (n_veg, 6) ndarray, not a DataFrame (`add_root_properties` crashed); now `_as_feddes_table` accepts both. Row-order `origin` still to check on a map that varies with the row (the test only varied along columns).
- 2026-11-16 **E vs T split (question from the author)**: `ACT. ETRA` (fort.777) = surface flux + root uptake, net of rain at the surface part. (a) Classic build used in my synthetic runs: `detout.f` writes only `ACT. ETRA` (4 columns), no split. (b) pyCATHY's importer docstring (`cathy_outputs.py`, commit 55bb7cf) mentions an "SCF-CAP patched `detout.f`" writing `ACT. TRAN`, `ACT. EVAP`, `ACT. ETRA` (6 columns), but NO such source file was found in the repos or examples (no `detout.f` writes them): unverified, need the author's `detout.f`. (c) withIrr source: `ETA(I)=surface+QTRANIE` (still summed in fort.777) but it also writes `output/rwu_series` (domain-total root water uptake vs time) and per-node `QTRANIE` (in `ckrw`-type outputs, empty unless the output flag is on). In the A/B runs `rwu_series` is identical for A and B (cum. rel. diff 2e-5), i.e. T is clean (gross) in both; the surface evaporation E stays net-of-rain. TODO: read `ACT. TRAN` / `rwu_series` as the gross transpiration in the analysis; E = ETRA - TRAN remains artefact-prone, which matters post-fire when LAI (hence T) drops.
- 2026-11-16 Default forcing changed to `etp_ts` (author's request): `FORCING_MODE_DEFAULT` in `pipeline_config.py` and `FORCING` in `run_scenarii_withETp_withLAI_ALL.sh`. Needs the ETp CSV (`agramon_treatments_ET.csv`, columns ET_0_wet / ET_0_dry) and, if the plot-derived feature id is not right, `--etp-ts-feature-id`. Old log rows without `forcing_mode` are still counted as `etp` by `run_post_process.py`.
- 2026-12-18 **LAI → vegetation classes were inert (todo_ben bug).** Agramon S2 LAI (`lai_monthly.nc`) is 0.10-0.70 (5-95 %), yearly median ~0.40 pre-fire and 0.16-0.24 post-fire, but `LAI_THRESHOLDS` was `[1, 1.5, 2, 2.5]`: in the committed hyp1 runs every cell is class 1 in all 119 months, so ZROOT/Feddes never followed LAI. Author chose fixed rescaled thresholds `[0.25, 0.35, 0.45, 0.55]` (same classes for burned and control). Plot 3 with them: 2016 classes 1-4 (31/41/21/6 %), 2021 95 % class 1, 2023 88 % class 1. New `--lai-thresholds` (driver, runner, hypotheses.toml) and `[vegetation] lai_thresholds` in data_paths.toml; logged as `lai_thresholds`; skip checks treat runs without it as legacy and rerun them. **All earlier Agramon runs (incl. hyp1) must be rerun.**
- 2026-12-18 **No-fire control catchments added** (from the author): `data/control_catchments_nofire/Control_catchments.shp` (EPSG:25830, 25 SHG sub-basins + 1 empty record, `Tratmnt` = 0, `subclss` 1-13, `Ll_2021..2023` annual rain?). Paths in `data_paths.toml [terrain] control_shapefile_*` / `CONTROL_SHAPEFILE_DIR`. The 13 `microcuencas_13` plots are all burned ("Control" there = burned, untreated). Closest controls: 705352 (140 ha, 1.8 km), 703522 (0.6 ha, 7 km), 704420 (8 ha, 8 km), 701752 (53 ha, 8 km). Not wired into the driver yet: needs a DEM and monthly LAI covering the chosen control (current DTM and LAI tile cover only the burned plots).
- 2026-12-18 **Control = same hillslope, no fire (author's choice for now).** No DEM/LAI yet for the no-fire basins, so the control reuses the burned plot's mesh and forcing with `--lai-scenario nofire` (pre-fire monthly LAI climatology per pixel from 2020-07-01; tile mean post-fire 0.45 vs observed 0.21). New `hyp5_nofire` (burned vs nofire, `control_variant = "nofire"` feeds the recovery metrics). Caveats: no inter-annual LAI variability after the fire in the control; Ks/soil unchanged (fire effect on Ks is a separate axis, hyp1 ksfire). Not run with CATHY yet.
- 2026-12-23 **ETa patch default changed to `gross` (author's request).** The old default `etp` set ETa = ETp on every day with ETp > rain (89 % of days in hyp7 net forcing, Oct 2016 to Dec 2024): patched ETa was about 12,000 mm for about 3,400 mm of rain, and equal in all runs with the same ETp. Outputs made before this keep the old `ACT. ETRA_patched` until it is recalculated from `ACT. ETRA`, rain and ETp.
- 2026-12-23 **Soil depth fixed to a uniform 3 m (author's choice).** The mesh had a flat base (`IVERT=1`), so the soil was 3 to 66 m thick on plot 3 and layer and water-table depths were wrong. Now `IVERT=0` and `INDP=4`. With PMIN -150 m, burned minus unburned ETa after the fire is -39 mm (was -40 mm); the 2-layer control transpires 23 mm more than the 1-layer one (was 3 mm). To rerun: 2-layer variants (hyp1, hyp6) and water-table starts (hyp3).
- 2026-12-25 **hyp3 water-table starts (author's choice).** One start at 5 m (`wt5`) replaces 0.5, 1 and 3 m, which put the water table inside the 3 m soil (1 and 3 m tried: CATHY stops in the first month). The cold-start control follows: `wt5_nospinup` replaces `wt1_nospinup`.
