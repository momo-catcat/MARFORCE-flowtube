# Changelog

## v2.1 (2026-12)

v2.1 corrects errors in v2.0. Results of v2.0 simulations with a continuous (lamp) OH source in a
flow tube change; results of v2.0 should not be used.

### Corrections (change the results)

- **Inlet treatment** (`cmd_calib5.py`, `set_boundlay_for_ode.py`, `model_onetube.py`,
  `model_twotubes.py`): the inlet column (z = 0) is held at the composition of the
  incoming gas throughout the simulation (`restore_inlet_column`). In v2.0, chemistry also acted on the
  inlet column, which transport never flushes, so products accumulated there as in a parcel that stays
  under the lamp indefinitely. This made fitted OH production rates far too low and photolysis appear
  far too important.
- **OH production and photolysis downstream of the lamp** (`cmd_calib5.py`): the rate array was restored
  in every loop iteration, so the OH source (`itProd`) and all photolysis reactions stayed active
  downstream of the illuminated section. Both are now switched off outside it.
- **Outlet average** (`meanconc_cal.py`): the radial nodes of each half profile are at (j + 1/2) dr; v2.0
  placed them at (j + 1) dr, half a cell too far out, which biased every outlet average high by about
  dr/R (about +3.4 % on a 60-point grid).
- **Dark-tube length** (`grid_parameters.py`): the axial spacing of the dark section is L1/Zgrid1 (v2.0:
  L1/(Zgrid1 - 1), one cell too long).
- **Failed ODE cells** (`ode_solv_numba_batch.py`): a cell in which LSODA fails is retried with tighter
  tolerances and the run stops with an error if it still fails (v2.0 wrote -1e6 into the first species
  and continued).
- **Convergence** (`model_onetube.py`, `model_twotubes.py`): a run is accepted as converged only after a
  minimum model time (several residence times), not after a fixed number of iterations.

### New (optional; default behaviour unchanged)

- **Per-species wall uptake** (`wall_uptake.py`, new; partial-uptake boundary in `odesolve3.py`):
  `modelparams.wall_uptake` sets an uptake coefficient per species (default: every species is lost on
  first wall contact, as before).
- **Outlet average option**: `final_output_method = 'mean'` (area average, default) or `'weighted'`
  (flow-weighted), as in v2.0; `outlet_average = 'area'` / `'flux'` is accepted as well.
- **Profile output** (`Run_flowtube.py`, `read_output_profile_file.py`): 2-D profile files are written
  xz-compressed (`*_profile_output.txt.xz`, about 11 times smaller); `read_output_profile` reads both the
  compressed and the uncompressed files.
- **Q2 check** (`Calcu_by_flow.py`): a warning if Q2 in the input file differs from the sample flow.

### Examples, mechanisms and documentation

- **Example 4** (`Start_SetParam_Isoprene_continuousOH.py`): Itx = 5.53e-5 s-1 (fitted to an H2SO4
  formation experiment with v2.1) instead of 1.9e-10 s-1, which was an artefact of the v2.0 inlet error;
  lamp photolysis mechanism; input file with Q1 including the sample flow and Q2 = 22.4 slpm (the v2.0 input
  had Q2 = 16 slpm, which v2.1 flags). Chemistry and transport are now coupled every 0.01 s, as in the
  paper runs (v2.0: 0.5 s, described as the publication setting; at 0.5 s OH and the products are
  underestimated by about an order of magnitude); convergence is tested per 0.1 s of model time.
- New mechanism `isoprene_reduced_plus_v5_LAMP.eqn`: photolysis rates tied to the lamp OH production rate
  (`itProd * M`) instead of `SUN * k`; `volatility_SIMPOL.csv` for the volatility wall-uptake mode.
- `paper_runs/` with `run_Isoprene_SUN_v2.py`, `run_SA_refit_v2.py`, command files, inputs and a Slurm
  script reproduces the simulations of the 2026 Br-MION2-Orbitrap / 1,2-ISOPOOH study.
- README: v2.1 example results, wall uptake (section 5.7), lamp photolysis (section 5.5), compressed
  profile output.

### Verification

- Transport against the analytical Gormley & Kennedy (1949) solution (`Start_SetParam_kinetic_test.py`):
  outlet / inlet within 0.2 % (22.5 slpm) and 0.6 % (10 slpm); v2.0: +1.9 % and +2.0 %.
- All examples run with v2.1 (README section 3). The H2SO4 and HOI calibration examples give about 3 %
  lower outlet concentrations than with v2.0 (outlet average correction).
- The paper runner gives identical outlet concentrations with this code and with the development code
  used for the 2026 study.
