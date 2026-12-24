# Nonlinear water in 2D: effect on the pressure field (24 December 2026)

## What was run

2D slice of the steel vessel: 450 mm inner diameter, 1.7 mm wall, 8 transducers at 40 kHz, grid 1 mm.
Each case was run twice with the same source: with linear water, and with nonlinear water (B/A = 4.96).
Nonlinearity was applied to the water only.
The elastic runs use `pstdElastic2D_nonlin`; the fluid runs, for comparison, use `kspaceFirstOrder2D_nlmask`.
Both solvers are in `modified_kwave_solvers/`.
The plane-wave test (`nonlin_planewave_test.m`) checks that the solver produces the correct second harmonic.

| Run | Length | Absorbers | Script |
|---|---|---|---|
| Short check, elastic and fluid | 3 ms | none | `case2_nonlin_2D.m`, `compare_nonlin.m` |
| Steady state, elastic | 20 ms | none | `settle_2D(true, 20e-3, true)` |
| Steady state, elastic | 20 ms | rubber + foam | `settle_2D(false, 20e-3, true)` |

The two 20 ms nonlinear runs took 4.4 h (no absorbers; the GPU was shared with the 3D run) and 1.1 h (rubber + foam).

## Results

Results of the 20 ms runs. The linear run of the same case is the reference.

| Quantity | No absorbers | Rubber + foam |
|---|---|---|
| Highest \|p\| in the water over the whole run | 1319.3 → 1329.4 kPa (+0.77 %) | 1642.3 → 1643.2 kPa (+0.05 %) |
| Steady highest \|p\| (mean of the last 2 ms) | 721.1 → 722.1 kPa (+0.14 %) | 883.5 → 884.5 kPa (+0.11 %) |
| Steady 40 kHz amplitude, field difference (rms) | 0.04 % | 0.02 % |
| Steady 80 kHz, largest value in the water | 9.0 kPa (1.3 % of the largest 40 kHz amplitude) | 5.4 kPa (0.65 %) |
| Largest 80 kHz during the run | about 20 kPa, at 7–11 ms | about 18 kPa, at 2 ms |
| 120 kHz | 1–5 kPa | 1–5 kPa |
| Time to settle within 5 % / 2 % per 10 cycles | 7.75 / 10.75 ms | 13.5 / 17.75 ms |

The settling times are the same as in the linear runs.

**Pressure against time.** The no-absorber case recorded the pressure over time at three points: the focus, the point of largest steady 40 kHz amplitude, and the point of the whole-run maximum. The figure is `settle_2D_nolayers_T20ms_nonlin_diff_time.png`.
- The nonlinear and linear curves lie on top of each other.
- The difference (nonlinear − linear) is mostly at 80 kHz.
- At the focus the difference grows to about ±20 kPa around 8 ms. It then falls to 1.3 % (rms) of the linear signal in the last 10 cycles.
- At the two high-pressure points the difference stays below ±12 kPa and is 0.3 % at the end.

The 3 ms runs give the same picture. The elastic and fluid solvers agree:

| 3 ms, no absorbers | Peak change | Map difference (rms) | 80 kHz at the focus | 120 kHz at the focus |
|---|---|---|---|---|
| Elastic | +0.77 % | 0.44 % | 3.1 % | 0.03 % |
| Fluid | +0.78 % | 0.43 % | 2.6 % | 0.03 % |

## Conclusion

At this drive level the nonlinearity of the water changes the pressure by less than 1 %. The peak, the steady field and the settling time are all practically unchanged. The only new content is a weak second harmonic: at most about 4 % of the local 40 kHz amplitude, and about 1 % once the field is steady. The linear model is therefore sufficient for the pressure levels in this vessel.

## Files

- `figures_logs/settle_2D_nolayers_T20ms_nonlin_diff_time.png`: pressure against time, linear vs nonlinear, with the difference. Look at this figure first.
- `figures_logs/settle_2D_<case>_T20ms_nonlin_vs_linear.png` and `_nonlin_log.txt`: comparison maps and tables. `<case>` is `nolayers` or `rubfoam`.
- `figures_logs/settle_2D_<case>_T20ms[_nonlin][_peaktime].png`: settling curves and the highest \|p\| against time.
- `figures_logs/nonlin2D_*`, `nl2D_*`: the 3 ms runs. `nonlin_planewave_test*`: the solver check.
- Results: `settle_2D_*_T20ms[_nonlin].mat`, `nl2D_*_results.mat`, `nonlin2D_*.mat`.
