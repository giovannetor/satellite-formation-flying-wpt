# Technical model

All quantities used in the code are SI (m, s, rad, W), except explicitly named degree and Wh fields. The chief-centered axes are radial R, along-track T, and normal N. The inertial axes are an idealized Earth-centered inertial frame with z along Earth's spin axis. No real epoch or Earth orientation model is needed for the internal test.

## Relative dynamics

For circular reference radius `a = R_E + h`, `n = sqrt(mu/a^3)`, and relative state `[x,y,z,xdot,ydot,zdot]`, the first-order CW equations are:

    xddot = 3 n² x + 2 n ydot
    yddot = -2 n xdot
    zddot = -n² z

The general closed-form solution is in `cw_analytic`; `cw_numeric` separately integrates the ODE. Both require small separation relative to chief orbital radius and circular reference motion. The bounded family used in this experiment is:

    x(t) = A cos(nt)
    y(t) = b - 2 A sin(nt)
    z(t) = C cos(nt + phi)

Differentiate to get the velocity and the initial state [A, b, C cos(phi), 0, -2nA, -nC sin(phi)]. Substitution verifies all three equations; ydot(0) = -2n x(0) eliminates secular drift for this family. Nonlinear dynamics need not preserve this property indefinitely.

## Nonlinear reference propagation

Compute R = r/|r|, N = (r × v)/|r × v|, T = N × R, and the orthonormal matrix Q = [R,T,N]. For the circular chief initialization, omega = [0,0,n] in RTN. Transform the deputy initial state with the transport term:

    r_d = r_c + Q rho
    v_d = v_c + Q (rho_dot + omega × rho)

Omitting omega × rho introduces an incorrect inertial velocity. Propagate each inertial state independently with DOP853 and the central gravity law a = -mu r/|r|^3. Recompute the chief RTN basis at every sample and recover rho = Q^T (r_d-r_c). This is independent of the CW approximation (not an independent software implementation). The additional J2 acceleration uses:

    f = (3/2) J2 mu R_E² / |r|^5
    q = 5 z² / |r|²
    a_J2 = f [x(q-1), y(q-1), z(q-3)]

Constants: mu = 3.986004418e14 m³/s², R_E = 6378137 m, J2 = 1.08262668e-3. J2 is a perturbation sensitivity run initialized from the same osculating states. The orientation basis uses positions and velocities; no rotating-frame velocity is reconstructed during J2 propagation.

For a time-dependent unit pole p(t) in the inertial state frame, replace z with the projection s = r · p(t). The vector perturbation is

    q = 5 s² / |r|²
    a_J2 = f [(q−1)r − 2s p(t)]

The vector form reduces to the component formula when p is inertial +Z. The chief and deputy integrators evaluate the same pole history at their own force evaluation times. The propagation stays in the inertial frame. The axisymmetric term depends on the pole direction alone.

Pass a callable returning the axis at time `t` to `propagate_eci` or `nonlinear_relative` with `use_j2=True, j2_pole=...`. The time argument is in seconds on the same origin as the propagation grid. For the reference epoch, `formation_wpt.earth_pole.load_gmat_pole()` loads the packaged EarthFixed +Z directions in EarthMJ2000Eq. See the [pole benchmark](../validation/gmat/README.md#packaged-pole-option) for the validity interval and interpolation.

## Simplified optical proxy

The chief nominal boresight is +T and deputy nominal receiving boresight is -T in the chief RTN frame. Thus both share a geometric off-axis proxy theta = acos(y/d), where d = |rho|. This is not a full spacecraft attitude model. The beam is assumed ideally centered within the pointing envelope; use an effective beam radius w(d) = sqrt(w0² + (alpha d)²) and the centered circular aperture integral of a Gaussian intensity profile F(d) = 1 - exp(-2 r_rx² / w(d)²). Use the illustrative aggregate geometry factor max(cos(theta),0)² and conversion efficiency eta:

    P_proxy = P_tx * eta * F(d) * max(cos(theta), 0)^2
    P_received = P_proxy if d_min <= d <= d_max and theta <= theta_max; else 0

A true optical link would need beam quality, wavelength, aperture effects, incidence geometry, residual tracking error, and power/thermal and attitude budgets. The model omits Earth occultation; close formation geometry in this nominal case does not require the beam to cross the Earth. It also omits eclipses and available transmitter electrical power.

## Optimization

With A and C fixed, maximize period-mean P_proxy by varying b in [90,300] m and phi in [-pi,pi]. The solver uses b/100 for conditioning and normalized constraints on 721 samples over one period:

    d >= d_min + 5 m
    d <= d_max - 5 m
    theta <= theta_max - 1 degree

The analytic family is periodic, so one orbit covers nominal recurring behavior. SLSQP is launched from nine phase values. Converged feasible candidates are compared by objective, then evaluated on a denser three-orbit grid. This approach does not prove a global optimum or feasibility between samples. Smooth proxy optimization is equivalent to gated power on a feasible nominal grid, but not necessarily in a perturbed or tighter envelope case.

Energy is trapezoidal integration of received power divided by 3600. Duty fraction is time-weighted gate availability. Access windows approximate gate changes by midpoints between adjacent samples, so crossing times have grid-dependent resolution.

## Additional application models

The same bounded CW family, design variables and 721-point nominal grid are used for each application. The optimizer accepts a model, dimensionless loss and vector of nonnegative normalized margins. Its cache is local to each solve. The RTN post-processing is vectorized across epochs.

### Optical communications

The aperture capture fraction and geometric efficiency proxy are unchanged, but photovoltaic conversion is replaced by a lumped optical efficiency of 0.5. Illustrative transmitter power is 1 mW and detector sensitivity is 50 microwatts. With detector power P_det, define the pre-gate optical margin in dB:

    M(t) = 10 log10(P_det(t) / P_sens)

The calculation clips the ratio to a small positive floating-point value before taking the logarithm; a zero-power geometry cannot satisfy the margin. The nominal objective maximizes the time mean of M (not the dB of mean linear power). Constraints are 100–350 m range with the existing 5 m design margins, a 15 degree geometric pointing envelope with 1 degree margin, and M >= 1 dB at each nominal sample. Access after propagation requires actual geometric gates and M >= 0 dB. The 1 dB design margin is a buffer, not the physical access threshold.

This is an illustrative optical power budget, not a communications performance or data-rate model. It has no wavelength-dependent detector noise, modulation, bandwidth, BER, tracking-error distribution or acquisition dynamics. It cannot certify a communications link.

### Proximity geometry

For a target separation d_ref = 220 m, the objective minimizes the time mean of ((d(t) - d_ref) / 100 m)^2; the reported metric is the RMS separation error in metres. Only the range constraints apply (100–350 m, with 5 m nominal design margin). Pointing constraints are irrelevant to this specific geometry-only objective. Availability here is the fraction of time inside the range envelope, not operational availability or a probability of safety.

This is a passive relative-orbit stand-off trade study. It does not model approach maneuvers, docking, station keeping, navigation uncertainty, collision probability or conjunction avoidance. Fixed radial and normal amplitudes prevent a trivial constant-distance design. The results are conditional on that selected orbit family, not a global optimum across arbitrary relative trajectories.

Both additional applications are evaluated for baseline and optimized initial states in CW, nonlinear two-body and J2 propagation, on the same dense three-orbit time grid. These are deterministic model comparisons, not experimental validation. See [the application notes](APPLICATIONS.md).
