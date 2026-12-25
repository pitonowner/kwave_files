# Nonlinear water in 3D: effect on the pressure field (25 December 2026)

## What was run

Full 3D model of the steel vessel: 450 mm inner diameter, 1.7 mm wall, 8 transducers at 40 kHz.
The grid is 464 × 464 × 296 at 1 mm, with no rubber or foam absorbers.
Each case was run twice with the same source: with linear water, and with nonlinear water (B/A = 4.96).
Nonlinearity was applied to the water only.
The elastic runs use `pstdElastic3D_nonlin`; the fluid runs, for comparison, use `kspaceFirstOrder3D_nlmask`.
Both solvers are in `modified_kwave_solvers/`.

| Run | Length | Script | Time |
|---|---|---|---|
| Short check, elastic and fluid | 3 ms | `case2_nonlin_3D.m`, `compare_nonlin.m` | 6–11 h each |
| Steady state, elastic, linear | 10 ms | `settle_3D(10e-3, 10, 10)` | 35.5 h |
| Steady state, elastic, nonlinear | 10 ms | `settle_3D(10e-3, 10, 10, true)` | 36.5 h |

The 10 ms runs measure the 40 kHz amplitude of the whole water volume over 10-cycle windows ending at 3, 5, 7.5, 9.75 and 10 ms. The nonlinear run also measures 80 kHz.

## Results

Results of the 10 ms runs:

| Quantity | Linear | Nonlinear | Change |
|---|---|---|---|
| Highest \|p\| in the water over the whole run (at 1.72 ms, point (8, 0, 15) mm) | 835.5 kPa | 831.9 kPa | −0.43 % |
| Steady highest \|p\| (mean of the last 2 ms) | 656.0 kPa | 656.2 kPa | +0.02 % |
| Steady 40 kHz amplitude, maximum in the water (10 ms) | 638.2 kPa | 638.2 kPa | 0.00 % |
| 40 kHz amplitude at the focus | 118.0 kPa | 118.0 kPa | −0.01 % |
| 40 kHz field difference over the whole water (rms) | | | ≤ 0.01 % in every window |
| Time to settle within 5 % / 2 % / 1 % per 10 cycles | 5.0 / 6.75 / 8.5 ms | 5.0 / 7.0 / 8.5 ms | about the same |

80 kHz created by the nonlinearity, over the whole water:

| Window end | Largest 80 kHz | As % of the largest 40 kHz | 80 kHz at the 40 kHz maximum |
|---|---|---|---|
| 3 ms | 6.2 kPa | 0.93 % | 0.14 % |
| 5 ms | 4.4 kPa | 0.71 % | 0.09 % |
| 7.5 ms | 5.3 kPa | 0.82 % | 0.24 % |
| 10 ms | 4.1 kPa | 0.65 % | 0.23 % |

At the focus, 80 kHz reaches 6.5 % of the local 40 kHz in the first 1.5 ms. That is relative to a weak focal signal of about 120 kPa. Later it stays at 0.5–3 %. 120 kHz is below 3 kPa.

The 3 ms runs agree. The elastic and fluid solvers give the same result:

| 3 ms | Peak change | Map difference (rms) | 80 kHz at the focus | 80 kHz near the maximum |
|---|---|---|---|---|
| Elastic | −0.43 % | 0.23 % | 4.0 % | 0.3 % |
| Fluid | −0.46 % | 0.22 % | 3.1 % | 0.3 % |

Comparing with 2D, the nonlinear effect in 3D is smaller: peak change −0.4 % vs +0.8 %, and steady 80 kHz 0.65 % vs 1.3 %. The 3D pressures are lower, and the effect grows with pressure.

## Conclusion

In 3D the nonlinearity of the water has no practical effect at this drive level:
- the peak changes by less than 0.5 %;
- the steady 40 kHz field and the settling time are unchanged;
- the second harmonic stays below 1 % of the largest 40 kHz amplitude once the field is steady.

Together with the 2D results (`REPORT_nonlin_2D.md`), this confirms that the linear model is sufficient for this vessel.

## Files

- `figures_logs/settle3D_nolayers_T10ms_nonlin_vs_linear.png`: highest \|p\| per 10 cycles, linear vs nonlinear, and 80 kHz at the focus. Look at this figure first.
- `figures_logs/settle3D_nolayers_T10ms_nonlin_log.txt`: all the tables above.
- `figures_logs/settle3D_nolayers_T10ms[_nonlin].png` and `_peaktime.png`: settling curves and the highest \|p\| against time.
- `figures_logs/nl3D_*`, `nl_compare_T3ms*`, `nl_diff_time_T3ms*.png`: the 3 ms runs. `nl_diff_time_T3ms*.png` shows pressure against time and the difference, for both 2D and 3D.
- Results: `settle3D_nolayers_T10ms[_nonlin]_results.mat`, `nl3D_*_results_onerun.mat`.
- Not in the repository (too large for GitHub): the whole-volume lock-in files `*_lockin3D.mat` (2.5 and 4.8 GB) and `nl3D_*_Pabs3D_onerun.mat` (650 MB each). They are on D: (`results_mat`).
