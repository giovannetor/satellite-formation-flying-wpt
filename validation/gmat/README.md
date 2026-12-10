# NASA GMAT propagation benchmark for v0.2.0

NASA GMAT R2026a completed four runs on 10 December 2026 using the spacecraft states from [commit `3655680`](https://github.com/giovannetor/satellite-formation-flying-wpt/commit/365568032cb4cad3f39dce4720fb22bf78a43909). The benchmark covers Wireless Power Transfer, Optical Communications, Proximity Geometry, and their shared baseline. Each run propagated one chief and four alternative deputy trajectories for 17,216.978445044395 s, or three nominal chief periods. Each deputy represents a separate formation. There are no mutual forces or maneuvers.

## Results

The original benchmark used an interpolation of the pole from each GMAT report in a separate Python integration. The values below are maximum and RMS norms of the sampled RTN position difference, in millimeters, at the nominal 2 s maximum step. Each RTN vector uses the propagated chief from its own model. Componentwise maxima and RMS for R, T and N, absolute inertial position differences for all spacecraft, and the 1 s results are in [the archived comparison](recorded/comparison.json).

| Formation | Two-body max / RMS | J2, repository pole max / RMS | J2, matched EarthFixed pole max / RMS |
|---|---:|---:|---:|
| Shared baseline | 0.00526 / 0.00185 | 0.89704 / 0.53084 | 0.01829 / 0.00740 |
| Wireless Power Transfer | 0.01366 / 0.00447 | 0.57162 / 0.33708 | 0.00930 / 0.00293 |
| Optical Communications | 0.02483 / 0.00818 | 0.60349 / 0.35792 | 0.01901 / 0.00810 |
| Proximity Geometry | 0.01684 / 0.00597 | 0.65269 / 0.38685 | 0.01403 / 0.00427 |

The benchmark limits were set at 1 mm maximum RTN norm, 0.3 mm RMS RTN norm, and 30 mm maximum absolute inertial position difference per spacecraft. These are numerical comparison limits. Two-body and matched-pole J2 met all three at both step caps. The fixed-pole repository J2 exceeded the RMS and inertial limits at both step caps. Its largest absolute position difference was 7.358 m, while the largest relative RTN difference was 0.897 mm. The chief and deputy experienced much of the same absolute displacement, leaving a smaller difference in relative position.

The 1 s repeat gave a maximum RTN difference across formations of 0.02566 mm for two-body and 0.02379 mm for matched-pole J2. The largest absolute position difference across the two step caps was approximately 1.26 mm in each matched model. The step repeat checks the scale of the discrepancy. It does not estimate an integration order or a continuous-time maximum.

![Maximum and RMS RTN discrepancies at the nominal step cap](recorded/rtn_comparison.png)

## Initial states, force models and frames

- [inputs.json](inputs.json) freezes the SI states and hashes of the three source summaries. The chief starts on the positive inertial X axis at 550 km altitude with 51.6° inclination. The shared baseline and power states come from `results/summary.json`. The communications and proximity states use the published optimized offsets and phases, the scenario's bounded CW initial conditions, and `deputy_initial` with the rotating-frame transport velocity. No optimizer was rerun for the benchmark.
- GMAT initializes all five spacecraft at A1ModJulian 21545.0 in EarthMJ2000Eq. Positions and velocities are converted from meters and meters per second to kilometers and kilometers per second. The repository's inertial axes are identified with EarthMJ2000Eq for this benchmark.
- Both GMAT force models use the same generated [gravity file](recorded/earth_j2.cof). It specifies µ = 398600.4418 km³/s², equatorial radius = 6378.137 km, J₂ = 0.00108262668, and fully normalized C̄₂₀ = −J₂/√5. Degree/order 0/0 gives central gravity. Degree/order 2/0 adds the single zonal coefficient. Drag, SRP, tides, relativistic corrections and third-body gravity are disabled.
- GMAT evaluates its spherical harmonics in EarthFixed. The repository's J₂ axis is fixed at inertial +Z. In this experiment the EarthFixed pole lies about 7.62 to 7.72 arcseconds from +Z. The matched-pole check recovers the EarthFixed-to-inertial rotation from the chief and baseline position directions reported in both frames. It fits a cubic spline to the resulting unit pole direction and normalizes it at every force evaluation. Python integrates the axisymmetric force from the same initial conditions with this pole. The additional Python integration uses GMAT's frame orientation history while independently solving the orbit. This check is local to the selected epoch and packaged Earth orientation data.

## Numerical settings and sampling

| Item | Setting |
|---|---|
| GMAT | R2026a official Windows x64 distribution. Console build `Mar 26 2026 15:02:55`. |
| Python | 3.12.14, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. |
| GMAT integrator | RungeKutta89 with `RSSStep`, accuracy `1e-12`, minimum step `0.001` s and maximum steps `2` s and `1` s. Each run uses its maximum step as the initial step. Stop tolerance `1e-6` s. |
| Python integrator | SciPy `DOP853`, `rtol=2e-12`, `atol=1e-8`, with state variables in SI. GMAT and SciPy use different error controls. |
| GMAT output | Synchronous Cartesian reports with 17-digit precision. Each file includes the initial state, accepted steps and final stop. 8,610 samples at the 2 s cap and 17,218 at the 1 s cap. |
| Time matching | Compare at reported elapsed seconds, cross-checked against the A1 epoch. Python evaluates its solution at these times using its integrator's dense output. GMAT states are used directly. The recorded final epoch differs from the target by approximately 0.15 μs. Millimeter-scale absolute residuals are comparable to the position scale of sub-microsecond time representation at orbital speed. |

The console logged that Python, MATLAB and Fmincon plugins did not load. The force models and report subscriber are native to GMAT, and all four mission logs show completion. This benchmark covers deterministic propagation for the stated initialization and horizon. Flight data, CW model accuracy, optical performance, optimizer validity and operational margins are outside its scope.

## Packaged pole option

The production Python propagator now accepts the EarthFixed pole through `--j2-pole gmat`. The installed package loads [288 approximate one-minute knots](../../formation_wpt/data/gmat_r2026a_pole.csv) reduced from the 2 s GMAT J2 report. It interpolates and normalizes them at the integrator's force evaluations. The table contains only pole directions and elapsed times. Python propagation requires the package and its normal dependencies. For the CLI, no GMAT executable, reference ephemeris, EOP download or network connection is required.

The table covers EarthMJ2000Eq from A1ModJulian 21545.0 through 17,216.978445044395 elapsed seconds. The final knot uses the nominal stop, about 0.15 μs after the reported stop. Endpoint rounding up to 2 μs is accepted, with the endpoint direction used for that rounding interval. For other dates or longer intervals, provide a pole callable appropriate for the inertial frame and integration times. The table gives the orientation for these three orbits from one epoch.

The comparison now exercises `formation_wpt.dynamics.propagate_eci` with the packaged pole for both the chief and deputy. The 1 s GMAT run was held out when producing the table. The maximum difference between its reconstructed pole and the packaged interpolation was 2.37 × 10⁻⁶ arcsec over that run. The maximum absolute inertial discrepancy across the five spacecraft and both step caps was 1.25 mm. All matched-model tolerances passed. The full component statistics for this implementation are in [packaged_pole_comparison.json](packaged_pole_comparison.json).

| Formation | Aligned J2 max / RMS at 2 s (mm) | Aligned J2 max / RMS at 1 s (mm) |
|---|---:|---:|
| Shared baseline | 0.01114 / 0.00434 | 0.00968 / 0.00374 |
| Wireless Power Transfer | 0.00940 / 0.00375 | 0.00883 / 0.00279 |
| Optical Communications | 0.00565 / 0.00164 | 0.00752 / 0.00381 |
| Proximity Geometry | 0.00630 / 0.00189 | 0.01081 / 0.00480 |

The following command regenerates the packaged pole table from the archived report.

```powershell
python validation/gmat/verify.py export-pole --output validation/gmat/recorded --pole-file formation_wpt/data/gmat_r2026a_pole.csv
```

## Reproduce

Download and unpack the [official NASA GMAT R2026a distribution](https://sourceforge.net/projects/gmat/files/GMAT/GMAT-R2026a/). The archived run used `gmat-win-R2026a.zip`, with local SHA-256 `f7b00bdeb51e75f5f0a93380a97109f0505e75396f69a43cd5583c21f5fed9fc`. The console and EOP file hashes are in [gmat_build.json](recorded/gmat_build.json). Run these commands from the repository root. Replace the example console path with the path from the unpacked distribution.

```powershell
python -m pip install -r requirements-tested.txt
python validation/gmat/verify.py run --output gmat-run --console C:/GMAT/bin/GmatConsole.exe
```

`run` creates the four GMAT scripts and gravity file, runs the console, checks the reports, and writes the comparison JSON and figure. `prepare --output gmat-run` writes just the GMAT inputs for manual runs. The generated GMAT scripts use absolute paths for the gravity file and reports. Regenerate them if the work directory moves.

The `recorded` folder contains the four losslessly compressed GMAT reports and their console logs. Local directory paths are abbreviated in the archived logs. Copy the folder to a scratch location and repeat the comparison with the packaged pole.

```powershell
Copy-Item validation/gmat/recorded gmat-recorded -Recurse
python validation/gmat/verify.py compare --output gmat-recorded
```
