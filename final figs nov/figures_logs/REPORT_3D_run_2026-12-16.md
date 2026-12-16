# 3D vessel simulation, run of 16 December 2026

Script: `case2_elastic_311_rubfoam_3D.m` (`RUN_MODE = 'onerun'`)
Full log: `figures_logs/rubfoam3D_rho12_dx1_onerun_log.txt`

## Result

The highest acoustic pressure in the water is **567 kPa**, at x = -9.0, y = 0.0, z = -80.9 mm.
This is 59 mm above the vessel bottom and 51 mm below the transducer height.
It occurs at t = 1.0686 ms and is a compression peak.

| Quantity (water only) | Value | Position (x, y, z) |
|---|---|---|
| Highest pressure (compression) | +566.99 kPa | (-9.0, 0.0, -80.9) mm |
| Lowest pressure (rarefaction) | -542.60 kPa | (-9.0, 0.0, -79.8) mm |
| Peak pressure at the focus | 332.92 kPa, at 0.862 ms | (0.0, 0.0, -29.9) mm |

Highest |p| in the other materials: rubber 18.3 kPa, foam 0.68 kPa, steel 3839 kPa, air 65.5 kPa.

## Model

- Steel vessel: inner diameter 450 mm, water height 280 mm. Air outside, with density set to 12 kg/m^3 for numerical stability.
- Rubber (4 mm) and foam (13 mm) on the wall opposite the transducers.
- 8 transducers, 40 kHz, continuous excitation, at z = -30 mm. Target face velocity 0.1101 m/s.
- Linear elastic solver `pstdElastic3D_peaksnap`: k-Wave's `pstdElastic3D` with added recording of the field at the moment of the maximum.
- Grid step 1 mm, time step 26.05 ns, 1.2 ms simulated (46073 steps). Computing time 5 h 53 min on one GPU.

## Checks

- Mean transducer face velocity in the first burst: 1.000 x target.
- The pressure at the saved moment equals the whole-run maximum (ratio 1.000000).
- The run of 14 December, with the same settings, gave 567.00 kPa at the same point.

## Limits

- **The pressure had not settled by 1.2 ms.** The maximum rises in steps as echoes return, so a longer run may give a higher value.
- **The steel wall is only one grid cell thick** at 1 mm. In 2D, a 1 mm grid gave about half the pressure of a 0.5 mm grid, so the absolute values here are uncertain.
- **The transducers are not driven equally.** Face velocity per element ranges from 0.076 to 0.150 m/s; only the mean matches the target. Mirrored elements also differ (for example 0.106 and 0.076 m/s).
- **Waves inside the foam are not resolved.** The grid supports 40 kHz waves in all materials except the foam (limit 30 kHz).
- Nonlinear propagation and cavitation are not included.

## Figures (`figures_logs/rubfoam3D_rho12_dx1_...`)

| File | Shows |
|---|---|
| `pmax_pmin_onerun.png` | Highest and lowest pressure at every point over the whole run |
| `pmax_XY_peak_onerun.png`, `pmax_XZ_YZ_peak_onerun.png` | Maximum of \|p\| over the whole run, slices through the maximum |
| `peakfield_XY_onerun.png`, `peakfield_XZ_YZ_onerun.png` | Pressure field at t = 1.0686 ms, the moment of the maximum |
| `peaktime_onerun.png` | Highest \|p\| in the water against time |
| `focus_facevel_onerun.png` | Pressure and particle velocity at the focus, face velocity per element |
| `geometry_check.png` | Geometry |
