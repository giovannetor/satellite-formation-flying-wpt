# Satellite Formation Flying & Relative Orbit Optimization

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white) ![SciPy](https://img.shields.io/badge/SciPy-SLSQP-0054A6?logo=scipy&logoColor=white) ![Tests](https://github.com/giovannetor/satellite-formation-flying-wpt/actions/workflows/tests.yml/badge.svg) ![License](https://img.shields.io/badge/License-MIT-blue)

Two satellites can follow many different relative trajectories even when they share the same reference orbit. Which geometry makes sense depends on what the spacecraft need to do: stay at a certain separation, maintain an optical link or transfer energy.

This Python project explores those trade-offs using a simple bounded formation in low Earth orbit. It combines analytical relative dynamics, numerical propagation, constrained optimization and a few mission-specific models. The aim is preliminary design and understanding the physics, rather than a flight-ready simulator.

![Baseline and optimized relative orbits in the chief RTN frame](results/relative_orbits.png)

*Example from the power-transfer case. The chief spacecraft is at the origin; the other trajectories are expressed in its rotating radial, along-track and normal frame.*

## Three applications, one orbital model

All three cases use the same reference orbit, fixed radial and normal amplitudes and baseline geometry. Only the mean along-track offset and the cross-track phase are optimized. Each case has a different objective and its own constraints.

| Application | Objective | Baseline | Optimized |
|:--|:--|--:|--:|
| Wireless power transfer | Mean electrical power proxy | 6.72 W | 11.21 W |
| Optical communications | Mean optical margin | 2.49 dB | 3.99 dB |
| Proximity geometry | RMS error from target separation | 65.03 m | 55.87 m |

The values are from a local run over three nominal orbits with the assumptions below. All three are reproduced by the CLI. The comparison is within the selected orbit family, not a proof of globally optimal formation design.

### 1. Wireless power transfer

A Gaussian beam model estimates how much light reaches a circular receiving aperture. A simplified off-axis efficiency factor and an assumed optical-to-electrical efficiency turn that into an electrical power proxy.

![Received power comparison](results/power.png)

Bringing the spacecraft closer improves capture. In this example the mean power proxy increases by about 67%, from 6.72 to 11.21 W, and the integrated energy changes from 32.12 to 53.63 Wh. The minimum nominal separation falls from 170 to 105 m, however, and the maximum off-axis angle increases from 11.92 to 16.60 degrees.

<p align="center">
  <img src="results/range.png" width="49%" alt="Power case: separation over time" />
  <img src="results/pointing.png" width="49%" alt="Power case: off-axis angle over time" />
</p>

There is a clear trade-off here: reducing the permitted angle from 20 to 10 degrees without re-optimizing cuts the optimized geometry's nominal link availability to about 35%, against about 65% for the baseline.

### 2. Optical communications

The same aperture model is used with a different transmitter power, optical efficiency and receiver sensitivity. The objective now maximizes mean optical power margin in dB, with a tighter pointing envelope and a minimum margin constraint at every nominal design sample.

The baseline minimum margin is 0.36 dB; the optimized result reaches about 1.53 dB, above the 1 dB design requirement. Both geometries meet the physical 0 dB access threshold in the nominal run. This is an optical power-margin proxy, not a BER, modulation or data-rate prediction.

### 3. Proximity geometry

For a stand-off target of 220 m, the objective minimizes the RMS deviation from the target while enforcing the sampled separation envelope. No optical pointing constraint is used in this case.

The error drops from 65.03 to 55.87 m (about 14%). The optimized trajectory still varies between approximately 140 and 298 m. With the chosen fixed orbital amplitudes it is not possible to independently control distance at every instant. This case is therefore a geometry study, not a rendezvous, docking or station-keeping controller.

Further details and additional numerical comparisons are in [the application notes](docs/APPLICATIONS.md).

## Reference scenario

| Parameter | Value |
|:--|--:|
| Circular orbit altitude | 550 km |
| Inclination | 51.6° |
| Simulation horizon | 3 orbital periods (4.78 h) |
| Radial / normal amplitude | 40 m / 30 m |
| Baseline along-track offset | 250 m |
| Physical separation envelope | 100–350 m |
| Nominal range margin | 5 m |
| Nominal optical pointing margin | 1° |
| Power transfer: transmitter / efficiency / pointing limit | 100 W / 35% / 20° |
| Communications: transmitter / sensitivity / pointing limit | 1 mW / 50 µW / 15° |
| Communications: optical efficiency / minimum design margin | 50% / 1 dB |
| Optical beam waist / divergence / receiver radius | 25 mm / 0.5 mrad / 40 mm |
| Proximity target separation | 220 m |

These are illustrative design inputs, not parameters of an operational spacecraft.

## Modeling and optimization

The analytical starting point is the Clohessy–Wiltshire (CW) model. For a circular reference orbit with mean motion $n$, radial, along-track and normal coordinates are denoted by $x$, $y$ and $z$. The bounded family used here is

$$x(t)=A\cos(nt),\qquad y(t)=b-2A\sin(nt),\qquad z(t)=C\cos(nt+\phi).$$

Here $A$ and $C$ are fixed amplitudes, while $b$ and $\phi$ are the design variables. The initial velocities follow by differentiation. This removes the secular term of the linearized solution but does not guarantee bounded nonlinear relative motion indefinitely.

The shared optimizer uses multi-start SLSQP, with normalized variables and constraints evaluated at 721 points over one period. The nominal solution is checked again on a denser three-orbit grid (about 2 s between samples). Both spacecraft are also propagated independently with nonlinear central gravity and then with J2, and their relative positions are reconstructed in the chief RTN frame.

A small local cache avoids repeating identical model evaluations during the optimization. The inertial-to-RTN projection is vectorized over the time history, with a test against the scalar implementation. The full derivation and assumptions are in [MODEL.md](docs/MODEL.md).

## Numerical checks

![Model discrepancy in the power transfer example](results/model_comparison.png)

For the original power study, the maximum CW versus two-body position discrepancy over three periods was approximately 0.26 m; adding J2 changed the relative trajectory by about 3.72 m compared with the two-body model. These discrepancies depend on the initial phase and numerical settings. The perturbed case can consume part of the nominal margin, which is why the linearized solution alone is not enough.

The test suite includes 17 automated checks covering CW solutions, frame transforms, nonlinear propagation, application models and optimization. NASA GMAT R2026a was also run for the three published v0.2.0 formations and their shared baseline. Two-body and pole-aligned J2 comparisons met the benchmark tolerances. The fixed-pole J2 produced a maximum absolute position difference of about 7.36 m over three orbits. With the optional bundled pole history, this difference fell to about 1.25 mm. See [the GMAT benchmark](validation/gmat/README.md) for the settings, results and archived ephemerides, and [Actions](https://github.com/giovannetor/satellite-formation-flying-wpt/actions) for CI status.

## Getting started

Python 3.10 or later. No API keys or commercial software are required.

~~~bash
git clone https://github.com/giovannetor/satellite-formation-flying-wpt.git
cd satellite-formation-flying-wpt
python -m venv .venv
~~~

Activate the environment: on Linux/macOS, use `source .venv/bin/activate`; on Windows PowerShell, use `.\.venv\Scripts\Activate.ps1`. Then:

~~~bash
python -m pip install -e ".[dev]"
python -m pytest -q
python -m formation_wpt.cli --output results
~~~

The default command runs all three applications. To run only one:

~~~bash
python -m formation_wpt.cli --case power --output results
python -m formation_wpt.cli --case communications --output results
python -m formation_wpt.cli --case proximity --output results
~~~

Use `--no-j2` to omit the perturbation sensitivity run. Each application writes its own summary; the power case also writes two time-history CSVs. A complete run produces seven plots and three JSON summaries. The CSVs are excluded from Git and can be regenerated locally.

Run all three applications with the packaged GMAT-aligned Earth pole using:

~~~bash
python -m formation_wpt.cli --case all --j2-pole gmat --output results-gmat-pole
~~~

The Python package includes the pole table, so this mode runs offline. It uses EarthMJ2000Eq at A1ModJulian 21545.0 and covers the three benchmark orbits. The default `--j2-pole fixed` uses inertial +Z. See [the benchmark](validation/gmat/README.md#packaged-pole-option) for the comparison and coverage.

The [tagged release check](.github/workflows/tag-gmat-smoke.yml) installs each new tagged version in a fresh Python environment and verifies all three applications without GMAT. To check an existing tag, run **Tagged release offline J2 check** from GitHub Actions on `main` and enter the tag name. Passing runs retain the generated results as an Actions artifact.

To change the altitude or optical parameters, start with [examples/custom_scenario.py](examples/custom_scenario.py). The case dataclasses in `design.py`, `power.py` and `applications.py` hold the assumptions.

## Repository layout

| Path | Purpose |
|:--|:--|
| [formation_wpt/dynamics.py](formation_wpt/dynamics.py) | CW solutions, inertial propagation, RTN and J2 |
| [formation_wpt/earth_pole.py](formation_wpt/earth_pole.py) | Packaged EarthFixed pole history for the GMAT benchmark |
| [formation_wpt/design.py](formation_wpt/design.py) | Scenario, shared constrained optimizer and power objective |
| [formation_wpt/power.py](formation_wpt/power.py) | Gaussian capture, optical gates, power and access windows |
| [formation_wpt/applications.py](formation_wpt/applications.py) | Communications and proximity objectives and outputs |
| [formation_wpt/cli.py](formation_wpt/cli.py) | Command-line studies and plot generation |
| [tests/](tests/) | Automated numerical checks |
| [results/](results/) | Generated results |
| [docs/](docs/) | Equations, application assumptions and verification |
| [examples/](examples/) | An alternative simulation scenario |

## Limitations and next steps

The current orbit family is deliberately small. The optimizer is local, with several starting points, and the separation constraints are checked on discrete samples rather than certified continuously. No relative navigation uncertainty, maneuver cost, collision probability, drag, solar radiation pressure or station-keeping controller is included. The optical model assumes ideal beam centering within a geometric pointing envelope, not real attitude control or tracking jitter.

A useful next step would be to extend the simulation horizon, introduce relative orbital elements or uncertainty propagation, and eventually optimize a wider formation family with maneuver and robustness constraints.

## References

- Clohessy, W. H. and Wiltshire, R. S. (1960). *Terminal Guidance System for Satellite Rendezvous*. Journal of the Aerospace Sciences.
- [MIT OpenCourseWare — Clohessy–Wiltshire equations](https://ocw.mit.edu/courses/16-346-astrodynamics-fall-2008/resources/lec_26/)
- [SciPy — SLSQP optimization](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-slsqp.html)
- [NASA — General Mission Analysis Tool](https://software.nasa.gov/software/GSC-19640-1)

---

Independent educational portfolio project. Initial implementation and subsequent extensions were developed with AI assistance; numerical results were generated and tested in the development environment. This is not a flight mission or an independently validated engineering product. [MIT license](LICENSE).
