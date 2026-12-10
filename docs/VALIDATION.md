# Numerical verification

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

## Independent propagation with NASA GMAT

NASA GMAT R2026a completed the two-body and J2 runs for all three v0.2.0 formations and their shared baseline. The [benchmark report](../validation/gmat/README.md) documents the force models, frame alignment, tolerances, discrepancies, scripts and raw ephemerides. The original published summaries predate these runs.

The packaged Python pole option was checked against both archived GMAT step sizes. Three additional tests cover the rotated-axis force, the bounds and time dependence of the pole table, and the use of the same pole history in both spacecraft propagations.

## Version 0.2: shared optimizer and additional objectives

The original nine tests are retained. Five added tests check communications power-margin arithmetic and gating, proximity geometry without a pointing constraint, dense-grid improvement and feasibility for each additional objective, and agreement of vectorized RTN projection with the scalar reference. All 14 passed in the local development run (Python 3.13 environment with NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8). The full three-application CLI was also executed. The CI workflow independently runs the tests and regenerates the outputs; consult GitHub Actions for its actual status.

In the nominal dense-grid results, the communications case improves mean optical margin from 2.491 to 3.990 dB while maintaining a minimum margin of about 1.535 dB. The proximity case reduces RMS stand-off error from 65.033 to 55.868 m. The power case retains its previous rounded results. J2 propagation consumes some nominal margins. These design results cover the modeled scenario and sampled constraints.
