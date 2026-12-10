# Application studies

A single bounded relative orbit is not equally good for every mission. In this example the chief is in a circular 550 km orbit, the radial and normal amplitudes are fixed at 40 and 30 m, and only the along-track offset and cross-track phase can change. Every case starts from the same reference geometry (250 m offset, zero phase). Optimize separately rather than adding incompatible metrics together.

| Case | Optimization objective | Nominal design constraints |
|---|---|---|
| Power transfer | Maximize mean electrical power proxy | Range and 20 degree pointing limit, with margins |
| Optical communications | Maximize mean logarithmic optical margin | Range, 15 degree pointing limit, 1 dB minimum margin, geometric buffers |
| Proximity geometry | Minimize RMS deviation from a 220 m stand-off | Range with buffer; no pointing constraint |

The baseline is a comparator, not necessarily a feasible solution to every design constraint. In particular its minimum optical margin is only 0.36 dB, below the communications design requirement of 1 dB, even though its access threshold is satisfied.

## Nominal results (three periods)

| Metric | Baseline | Optimized |
|---|---:|---:|
| Power, mean electrical proxy | 6.72 W | 11.21 W |
| Communications, mean margin | 2.49 dB | 3.99 dB |
| Communications, minimum margin | 0.36 dB | 1.53 dB |
| Proximity, RMS range error | 65.03 m | 55.87 m |

The proximity improvement is about 14.1%, but substantial periodic range variation remains: approximately 140–298 m. This is expected because the orbital amplitudes are fixed; the algorithm is not a range-control system. The communications result trades range against a tighter pointing envelope; the mean margin and worst margin are different measures.

Nominal optimized offsets are approximately 180.62, 200.91 and 216.55 m respectively. The sign of a near-90-degree optimal phase can change between numerical runs because the nominal objective is symmetric in this example. Perturbed results can consequently differ. Inspect the generated JSON rather than assuming identical J2 histories.

## Why propagate beyond CW?

J2 changes the predicted geometry. In the local reference run the optimized communications maximum pointing angle rose from 14.00 to about 14.42 degrees, still within the assumed 15-degree physical envelope but using part of the one-degree design buffer. The proximity minimum range fell from about 139.81 to 135.91 m. These comparisons are short-duration, deterministic checks. They do not establish long-term feasibility.

## Reproduce

Run the command-line interface with the desired case:

    python -m formation_wpt.cli --case communications --output results
    python -m formation_wpt.cli --case proximity --output results

Each writes its own plot and JSON summary. Add --no-j2 only if deliberately omitting that sensitivity case. Use the full default run for cross-case comparison.

Change the dataclasses in a separate experiment script rather than modifying the propagation equations for each case. The [technical model](MODEL.md) explains the equations and the [verification notes](VALIDATION.md) explain the checks.
