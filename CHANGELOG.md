# Changelog

## v0.3.0

### NASA GMAT propagation benchmark

- Ran NASA GMAT R2026a for Wireless Power Transfer, Optical Communications, Proximity Geometry, and their shared baseline. Each formation was propagated for three orbits under central gravity and J₂, with maximum steps of 2 s and 1 s.
- The two-body and pole-aligned J₂ comparisons met the numerical tolerances at both step settings. Across the three optimized formations, aligned J₂ had a maximum relative RTN position difference of 0.011 mm. The largest absolute position difference across the benchmark was about 7.36 m with the fixed inertial pole and 1.25 mm with the aligned pole.
- The repository includes the initial states, GMAT script generator, gravity coefficients, console logs, archived Cartesian ephemerides, and componentwise RTN comparison results. [Benchmark and reproduction instructions](https://github.com/giovannetor/satellite-formation-flying-wpt/tree/v0.3.0/validation/gmat)

### Run the GMAT-aligned J₂ model without GMAT

Install the tagged Python package and run the three applications:

```bash
python -m pip install "git+https://github.com/giovannetor/satellite-formation-flying-wpt.git@v0.3.0"
python -m formation_wpt.cli --case all --j2-pole gmat --output results-gmat-pole
```

The package includes the EarthFixed pole table, so propagation runs offline after installation. The table covers the reference epoch A1ModJulian 21545.0 and three nominal orbits in EarthMJ2000Eq. The default pole is fixed at inertial +Z.
