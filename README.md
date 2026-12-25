# MATLAB code: seasonal timing of malaria-hookworm co-infection

One stand-alone script per table and figure. All scripts share the model
functions in `functions/` and write their results to `output/`.

| Script | Produces | Approx. MATLAB run time |
|---|---|---|
| `Table3_calibration.m` | Fitted parameters, reproduction numbers, Table 3, Section 3.2 values; writes `output/fitted_parameters.csv` (run first) | 10-20 min |
| `Check_numerics.m` | RK4 vs ode45/ode15s; 300 vs 500 years (Section 2.4) | 5 min |
| `Fig1_model_schematic.m` | Fig. 1 | seconds |
| `Fig2_climate.m` | Table 1 (harmonic coefficients) and Fig. 2 | seconds |
| `Fig3_profiles.m` | Fig. 3 | 1 min |
| `Fig4_lags.m` | Table 4 and Fig. 4 (50 refits of full and neutral models) | 2-3 h |
| `Table5_pathways.m` | Table 5 | 15-30 min |
| `Fig5_sensitivity.m` | Section 3.6 and Fig. 5 (200 parameter sets) | 2-3 h |
| `Table6_control.m` | Table 6 and Section 3.7 (deworming, nets, survey comparisons) | 5-10 min |
| `Fig6_identifiability.m` | Fig. 6, warm-start and RSE columns of Table 7 | 1-2 h |
| `run_all.m` | Everything, in order | |

Data: `data/climate_normals.csv` (monthly normals), `data/lhs_sample.csv`
(the 200 Latin hypercube parameter sets; column 18 is log10 of d_m).

Notes
- Base MATLAB only, except `lhsdesign` when `REGENERATE = true` in `Fig5_sensitivity.m`.
- The model is integrated with a fixed-step fourth-order Runge-Kutta scheme
  (step 0.25 day) under repeated annual forcing; day 0 is 1 January.
- `parfor` can replace the outer loops of `Fig4_lags.m` and `Fig5_sensitivity.m`.
- The PINN refinement of Table 7 is not part of this package.
- Run times are estimates for a recent desktop; please record the MATLAB version used.
