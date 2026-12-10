# Verification and external validation plan

## Executed checks

Run `python -m pytest -q` after editable installation. The included suite tests:

1. General-state analytical CW vs numerical CW.
2. Periodicity of the bounded family.
3. RTN orthonormality and correct rotating-frame transport velocity.
4. Small-separation CW agreement with nonlinear two-body propagation.
5. J2 equatorial acceleration against its scalar expression.
6. Optical range and angle gates, capture bounds and decreasing power with range.
7. Constant-power quadrature.
8. Improvement over baseline and nominal margin feasibility on a dense grid.
9. Access-window boundary handling.

The nominal CLI also reports energy conservation in the central-gravity cases, model discrepancy across three periods, sample-level margins, optimizer convergence, and J2/pointing sensitivity. All nine tests passed locally in the original development run. This is numerical verification and model cross-checking, not validation against flight or optical experiments.

## Independent external cross-check: NASA GMAT (not executed)

Install GMAT from the NASA software catalog: https://software.nasa.gov/software/GSC-19640-1 . The following is a manual procedure, not a verified GMAT script; menu/parameter names may differ by version.

1. Run the Python experiment. Open results/summary.json. Choose cases.optimized, which contains initial_chief_eci_si and initial_deputy_eci_si in Cartesian order [x,y,z,vx,vy,vz]. Divide all six entries by 1000 to get km and km/s. Set both spacecraft at the same chosen epoch. Use the same inertial equatorial coordinate frame for both (e.g. EarthMJ2000Eq, aligning the model's idealized axes to it). No true epoch is modeled in Python.
2. Configure central Earth gravity only, with the same mu if possible (398600.4418 km³/s²). Disable drag, SRP, third bodies and other forces. Select a high-accuracy numerical integrator and document tolerances. If using a gravity file with different constants, document them. Avoid applying maneuvers.
3. Propagate both spacecraft synchronously for 3 * period_s (about 17216.978445 s). Export time relative to the common epoch and both Cartesian position/velocity states at common times. Use output cadence <= 2 s if possible; interpolation or resampling errors must be recorded.
4. Construct the chief RTN basis at each exported time (same equations as MODEL.md), then compute Q.T @ (r_deputy-r_chief), converting position back to meters. Compare with the Python two-body column histories at matching times. First check t=0, then compute max and RMS RTN position discrepancy. Do not compare directly with CW to claim exact agreement: CW has truncation error.
5. Repeat using an Earth gravity model with degree 2/order 0 (J2 only). Align axes, Earth radius and gravity coefficients as closely as possible; GMAT's frame/time conventions may differ from the simplified Python model. Document the settings and differences.
6. Record software version, input files, exported ephemerides, comparison plots and error metrics. Define an acceptance threshold based on required fidelity and numerical precision before claiming agreement. A nontrivial discrepancy should prompt a units/frame/time/force-model audit, not an adjusted threshold.

No GMAT installation or flight data were available in the development environment, so no independent GMAT or flight comparison is claimed.

## Version 0.2: shared optimizer and additional objectives

The original nine tests are retained. Five added tests check communications power-margin arithmetic and gating, proximity geometry without a pointing constraint, dense-grid improvement and feasibility for each additional objective, and agreement of vectorized RTN projection with the scalar reference. All 14 passed in the local development run (Python 3.13 environment with NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8). The full three-application CLI was also executed. The CI workflow independently runs the tests and regenerates the outputs; consult GitHub Actions for its actual status.

In the nominal dense-grid results, the communications case improves mean optical margin from 2.491 to 3.990 dB while maintaining a minimum margin of about 1.535 dB. The proximity case reduces RMS stand-off error from 65.033 to 55.868 m. The power case retains its previous rounded results. J2 propagation consumes some nominal margins; no robust design, flight verification or GMAT run is claimed.
