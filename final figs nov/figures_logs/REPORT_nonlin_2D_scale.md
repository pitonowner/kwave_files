# Nonlinear water in 2D at 10× and 100× input (27 December 2026)

## What was run

The 2D vessel model from `REPORT_nonlin_2D.md` (450 mm inner diameter, 1.7 mm steel wall, 8 transducers at 40 kHz, grid 1 mm, B/A = 4.96 in the water only) was run with the source amplitude multiplied by 10 and by 100.
Linear runs scale exactly with the input, so the linear reference at S× is S times the 1× linear trace; no linear reruns were needed.

| Case | Input | Length | Result | Command |
|---|---|---|---|---|
| No absorbers | 100× (check) | 1 ms | finished, non-physical (see below) | `settle_2D(true, 1e-3, true, 100)` |
| No absorbers | 10× | 10 ms | OK, 35 min | `settle_2D(true, 10e-3, true, 10)` |
| No absorbers | 100× | 10 ms | **unstable** after 35 min | `settle_2D(true, 10e-3, true, 100)` |
| Rubber + foam, water absorption | 1× linear | 10 ms | OK, 34 min | `settle_2D(false, 10e-3, false, 1, true)` |
| Rubber + foam, water absorption | 1× | 10 ms | OK, 34 min | `settle_2D(false, 10e-3, true, 1, true)` |
| Rubber + foam, water absorption | 10× | 10 ms | OK, 36 min | `settle_2D(false, 10e-3, true, 10, true)` |
| Rubber + foam, water absorption | 100× | 10 ms | **unstable** after 39 min | `settle_2D(false, 10e-3, true, 100, true)` |

Water absorption is 0.0022 dB/(MHz²·cm), the value for real water (`medium.alpha_coeff_compression` in the water, power 2).
The 1× no-absorber reference is the first 10 ms of the 20 ms runs from 24 December.

New options in `settle_2D.m`: `SCALE` (input factor, 4th argument) and `WABS` (water absorption, 5th argument).
The figures were made with `plot_nonlin_scale_2D('nolayers')` and `plot_nonlin_scale_2D('rubfoam_wabs')`.

## Results

Pressure against time at the focus and at the point nearest the whole-run maximum, nonlinear vs linear (first 10 ms).
The difference is given in kPa/MPa and in % of the largest linear |p| at that point.
The last column is the 80 kHz amplitude as % of the 40 kHz amplitude over the last 10 cycles.

**No absorbers**

| Input | Point | Largest \|p\|, linear → nonlinear | Largest difference | 80 kHz / 40 kHz, linear → nonlinear |
|---|---|---|---|---|
| 1× | focus | 1.03 → 1.04 MPa | 21.6 kPa (2.1 %) | 0.37 % → 3.8 % |
| 1× | near the maximum, (4, 0) mm | 1.30 → 1.31 MPa | 11.7 kPa (0.9 %) | 0.27 % → 1.6 % |
| 10× | focus | 10.3 → 11.4 MPa | 2.26 MPa (22 %) | 0.37 % → 33.6 % |
| 10× | near the maximum, (4, 0) mm | 13.0 → 14.3 MPa | 1.25 MPa (9.6 %) | 0.27 % → 12.8 % |

Whole-run maximum in the water: 1×: 1319 → 1329 kPa (+0.8 %); 10×: 13.19 → 14.27 MPa (+8.2 %).
Settling time (5 % per 10 cycles) is 7.75 ms at both 1× and 10×.

**Rubber + foam, with water absorption**

| Input | Point | Largest \|p\|, linear → nonlinear | Largest difference | 80 kHz / 40 kHz, linear → nonlinear |
|---|---|---|---|---|
| 1× | focus | 695 → 692 kPa | 11.2 kPa (1.6 %) | 5.0 % → 7.0 % |
| 1× | near the maximum, (−11, 0) mm | 1.64 → 1.64 MPa | 9.0 kPa (0.5 %) | 0.27 % → 0.34 % |
| 10× | focus | 6.95 → 7.61 MPa | 1.31 MPa (19 %) | 5.0 % → 64 % |
| 10× | near the maximum, (−11, 0) mm | 16.4 → 16.4 MPa | 0.99 MPa (6.0 %) | 0.27 % → 4.3 % |

Whole-run maximum in the water: 1×: 1642.2 → 1643.1 kPa (+0.05 %); 10×: 16.42 → 16.51 MPa (+0.6 %).
At 1× the steady 40 kHz field differs by 0.01 % (rms) and the largest steady 80 kHz is 4.2 kPa (0.45 % of the largest 40 kHz amplitude).
The focus has a small steady 40 kHz amplitude (about 73 kPa at 1×), so its 80 kHz ratio is large; the 5 % in the linear run is not a harmonic but the window effect of a field that is not yet steady.

**Effect of water absorption.** It is negligible at 40 kHz: the linear whole-run maximum is 1642.2 kPa with absorption and 1642.3 kPa without (20 ms run of 22 December).
At 40 kHz, 0.0022 dB/(MHz²·cm) is about 3.5·10⁻⁶ dB/cm, a few hundredths of a dB over the whole vessel.

## Limits of the model at high input

- The nonlinear water stiffness is λ + (2 + B/A)·p = λ + 6.96·p, with λ = ρc² ≈ 2.2 GPa. It falls to zero at p ≈ −315 MPa.
- At 100× the 1 ms check reached a largest |p| of 508 MPa at 0.48 ms, against 132 MPa linear. This is non-physical, and both 10 ms runs at 100× went unstable.
- Real water cannot hold such tension: it cavitates at roughly −0.1 to −10 MPa. The model has no cavitation, so already at 10× (negative peaks of about −10 MPa) the results describe water that does not cavitate and are only indicative.

## Conclusion

- At the real drive level (1×) the nonlinearity changes the pressure by less than about 2 %, with or without absorbers and water absorption. The linear model is sufficient, as in `REPORT_nonlin_2D.md`.
- At 10× the effect grows about 100 times, as expected for a quadratic effect: differences of 6–22 % and a strong 80 kHz harmonic. Here the linear model is no longer adequate; at this level cavitation would also have to be considered.
- At 100× the model breaks down (non-physical pressure, instability).
- Water absorption does not matter at 40 kHz.

## Files

- `figures_logs/settle_2D_<case>_nonlin_x<S>_pressure_time.fig/.png`: pressure and difference against time at the focus and near the maximum. `<case>` is `nolayers_T10ms` or `rubfoam_T10ms_wabs`, `<S>` is 1 or 10. Look at these first.
- `figures_logs/settle_2D_<case>[_nonlin][_x<S>][_peaktime].png` and `_log.txt`: settling curves, highest |p| against time and run logs, including the failed 100× runs.
- `figures_logs/settle_2D_rubfoam_T10ms_wabs_nonlin_vs_linear.png`: 1× comparison maps.
- `figures_logs/nl3D_elastic_T3ms_pressure_time.fig/.png`: the 3D counterpart at 1× (3 ms, focus and near the maximum).
- Results: `results_mat/settle_2D_nolayers_T10ms_nonlin_x10.mat`, `results_mat/settle_2D_nolayers_T1ms_nonlin_x100.mat`, `results_mat/settle_2D_rubfoam_T10ms_wabs[_nonlin][_x10].mat`.
- Scripts: `settle_2D.m` (with `SCALE` and `WABS`), `plot_nonlin_scale_2D.m`, `plot_nonlin_distortion_3D.m`.

## Repository layout change

All `.mat` result files moved from `final figs nov/` to `final figs nov/results_mat/`. The scripts now read and write them there (`resDir = fullfile(<folder>, 'results_mat')`).
