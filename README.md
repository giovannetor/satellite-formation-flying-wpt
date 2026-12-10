# Satellite Formation Flying for Wireless Power Transfer

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white) ![SciPy](https://img.shields.io/badge/SciPy-SLSQP-0054A6?logo=scipy&logoColor=white) ![License](https://img.shields.io/badge/License-MIT-blue)

How close should two satellites fly if one is meant to transfer energy to the other using a laser? Getting closer improves optical capture, but it also reduces separation margins and can make pointing more demanding. This project explores that trade-off through a small, reproducible astrodynamics study in Python.

The goal is to design a bounded relative orbit, optimize its geometry for an illustrative optical link and check whether the result still holds when the orbital model becomes more realistic.

![Three-dimensional relative trajectories in the chief satellite's RTN frame](results/relative_orbits.png)

*Baseline and optimized trajectories in the rotating radial, along-track and normal (RTN) frame. The chief spacecraft is at the origin.*

## What the simulation found

For the nominal three-orbit case, the optimized formation improves the mean received electrical power proxy from **6.72 W to 11.21 W (+67.0%)**, while satisfying the sampled range and pointing constraints.

| Metric | Baseline | Optimized |
|:--|--:|--:|
| Along-track offset | 250.00 m | 180.62 m |
| Minimum separation | 170.00 m | 105.00 m |
| Maximum separation | 330.00 m | 262.34 m |
| Maximum off-axis angle | 11.92° | 16.60° |
| Mean electrical power proxy | 6.72 W | 11.21 W |
| Integrated energy proxy | 32.12 Wh | 53.63 Wh |
| Nominal link availability | 100% | 100% |

![Received power comparison over three orbits](results/power.png)

The improvement comes with a cost: the optimized formation is more demanding in terms of pointing. If the allowed off-axis angle is reduced from 20° to 10°, without re-optimizing, its availability drops to 35.2%, compared with 64.5% for the baseline. This is a useful reminder that maximizing power alone does not necessarily produce a better mission design.

<p align="center">
  <img src="results/range.png" width="49%" alt="Inter-spacecraft distance over time" />
  <img src="results/pointing.png" width="49%" alt="Off-axis pointing angle over time" />
</p>

## The scenario

Two spacecraft share a near-circular LEO reference orbit. The transmitting spacecraft is the chief; the receiving spacecraft follows a bounded relative trajectory. The radial and cross-track amplitudes are fixed, while the mean along-track offset and cross-track phase are free design variables.

| Assumption | Value |
|:--|--:|
| Chief altitude / inclination | 550 km / 51.6° |
| Simulation horizon | 3 orbits (4.78 h) |
| Radial / cross-track amplitude | 40 m / 30 m |
| Allowed separation | 100–350 m |
| Allowed off-axis angle | 20° |
| Nominal design margins | 5 m / 1° |
| Optical transmitted power | 100 W |
| Effective beam waist / divergence | 25 mm / 0.5 mrad |
| Receiver radius | 40 mm |
| Optical-to-electrical efficiency | 35% |

These are deliberately illustrative inputs, not specifications from a real spacecraft or company.

## How it works

**1. Relative orbital dynamics.** The first model uses the analytical Clohessy–Wiltshire equations for small separations around a circular reference orbit. A bounded family is constructed by removing the first-order secular drift term.

$$x(t)=A\cos(nt),\qquad y(t)=b-2A\sin(nt),\qquad z(t)=C\cos(nt+\phi)$$

Here, $n$ is the chief's mean motion, $A$ and $C$ are fixed amplitudes, and $b$ and $\phi$ are the two design variables.

**2. Optical transfer.** A simplified Gaussian beam model estimates the fraction captured by the receiving aperture. A geometric off-axis factor and an assumed conversion efficiency produce an electrical power proxy. Transfer is enabled only within the prescribed range and pointing envelope.

**3. Constrained optimization.** SciPy's SLSQP solver searches for the offset and phase that maximize mean power. Nine starting phases are tested, with range and angular margins enforced on a one-orbit grid. The selected solution is evaluated again on a denser three-orbit grid.

**4. Model cross-check.** Both spacecraft are propagated independently in an inertial Cartesian frame using central gravity, then with Earth's J2 perturbation. Their relative positions are reconstructed in the chief's RTN frame and compared with the analytical solution.

For derivations, coordinate transformations and the optical equations, see [the technical model](docs/MODEL.md).

## Numerical verification

![Differences between the analytical and nonlinear orbital models](results/model_comparison.png)

| Check (optimized case) | Maximum discrepancy |
|:--|--:|
| Analytical CW vs numerical CW | 3.63 × 10⁻⁹ m |
| CW vs nonlinear two-body | 0.263 m |
| Nonlinear two-body vs J2 | 3.720 m |

The J2 case reduces the minimum separation to 103.40 m. It stays above the assumed 100 m limit during the sampled interval, but consumes part of the original design margin. A longer simulation and station-keeping analysis would be needed before drawing operational conclusions.

All nine automated tests passed in the bundled development run. They cover relative dynamics, frame transformations, gravity, optical gates, energy integration, access windows and optimizer feasibility. These are internal numerical checks, not flight validation. The [verification notes](docs/VALIDATION.md) include a procedure for an external NASA GMAT comparison, which has not yet been performed.

## Run it locally

Python 3.10 or later is required. No paid software or API keys are needed.

```bash
git clone https://github.com/giovannetor/satellite-formation-flying-wpt.git
cd satellite-formation-flying-wpt
python -m venv .venv
```

Activate the virtual environment (`source .venv/bin/activate` on Linux/macOS, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell), then run:

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python -m formation_wpt.cli --output results
```

On Windows, if activation is blocked, use `.venv\Scripts\python.exe` instead of `python` for the three commands above.

The simulation generates five plots, a JSON summary and two time-history CSVs. The CSVs are excluded from Git and can be regenerated locally. To explore an alternative altitude and transmitted power, run:

```bash
python examples/custom_scenario.py
```

The pinned development dependencies are in [requirements-tested.txt](requirements-tested.txt); use Python 3.13 for that environment.

## Repository map

| Path | Purpose |
|:--|:--|
| [`formation_wpt/dynamics.py`](formation_wpt/dynamics.py) | CW dynamics, inertial propagation, RTN transforms and J2 |
| [`formation_wpt/power.py`](formation_wpt/power.py) | Optical model, power, energy and access windows |
| [`formation_wpt/design.py`](formation_wpt/design.py) | Scenario and constrained optimization |
| [`formation_wpt/cli.py`](formation_wpt/cli.py) | Reproducible simulation and plot generation |
| [`tests/`](tests/) | Automated numerical checks |
| [`results/summary.json`](results/summary.json) | Machine-readable results and initial states |
| [`docs/`](docs/) | Model assumptions, verification and study notes |
| [`examples/`](examples/) | An alternative simulation scenario |

## Where to take this next

The model currently assumes ideal beam centering within a pointing cone. It does not include realistic attitude control, tracking jitter, eclipses, thermal constraints, atmospheric drag, solar radiation pressure or station-keeping costs. Its sampled separation constraints are not a collision safety guarantee, and the two-variable optimization is not a proof of global optimality.

The most useful extensions would be an independent GMAT cross-check, longer-duration propagation, uncertainty analysis and a robust formation design that balances power transfer against pointing and maneuver requirements.

## References

- Clohessy, W. H. and Wiltshire, R. S. (1960). *Terminal Guidance System for Satellite Rendezvous*. Journal of the Aerospace Sciences.
- [MIT OpenCourseWare — Clohessy–Wiltshire equations](https://ocw.mit.edu/courses/16-346-astrodynamics-fall-2008/resources/lec_26/)
- [SciPy — SLSQP optimization](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-slsqp.html)
- [NASA — General Mission Analysis Tool](https://software.nasa.gov/software/GSC-19640-1)

---

Independent educational portfolio project; not affiliated with ORiS, NASA or a flight mission. The initial code and documentation were developed with AI assistance. The reported numerical results were generated and tested in the development environment. Licensed under [MIT](LICENSE).
