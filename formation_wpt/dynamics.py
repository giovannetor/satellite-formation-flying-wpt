"""CW relative dynamics and independent inertial Cartesian propagation. SI units."""
import numpy as np
from scipy.integrate import solve_ivp

MU = 3.986004418e14  # m^3/s^2
R_E = 6378137.0     # m, equatorial reference radius
J2 = 1.08262668e-3


def mean_motion(altitude_m):
    return np.sqrt(MU / (R_E + altitude_m)**3)


def cw_rhs(t, state, n):
    x, y, z, vx, vy, vz = state
    return np.array([vx, vy, vz, 3*n*n*x + 2*n*vy, -2*n*vx, -n*n*z])


def cw_analytic(t, state, n):
    """Closed-form CW solution; x radial, y along-track, z orbit normal."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    x, y, z, vx, vy, vz = np.asarray(state, dtype=float)
    u = n*t
    c, s = np.cos(u), np.sin(u)
    return np.column_stack((
        (4-3*c)*x+s*vx/n+2*(1-c)*vy/n,
        6*(s-u)*x+y-2*(1-c)*vx/n+(4*s-3*u)*vy/n,
        c*z+s*vz/n,
        3*n*s*x+c*vx+2*s*vy,
        6*n*(c-1)*x-2*s*vx+(4*c-3)*vy,
        -n*s*z+c*vz))


def cw_numeric(t, state, n):
    sol = solve_ivp(cw_rhs, (t[0], t[-1]), state, args=(n,), t_eval=t,
                    method="DOP853", rtol=1e-11, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y.T


def bounded_state(n, radial_amplitude_m, offset_m, normal_amplitude_m, phase_rad):
    """x=A cos(nt), y=b-2A sin(nt), z=C cos(nt+phase). No secular CW drift."""
    A, b, C, phi = radial_amplitude_m, offset_m, normal_amplitude_m, phase_rad
    return np.array([A, b, C*np.cos(phi), 0., -2*n*A, -n*C*np.sin(phi)])


def rtn_basis(r, v):
    R = r/np.linalg.norm(r)
    h = np.cross(r, v)
    N = h/np.linalg.norm(h)
    T = np.cross(N, R)
    return np.column_stack((R, T, N))


def chief_initial(altitude_m, inclination_deg):
    r = R_E + altitude_m
    v = np.sqrt(MU/r)
    i = np.deg2rad(inclination_deg)
    return np.array([r, 0., 0., 0., v*np.cos(i), v*np.sin(i)])


def deputy_initial(chief, relative):
    """RTN rotating-frame state -> inertial state at circular initialization."""
    r, v = chief[:3], chief[3:]
    Q = rtn_basis(r, v)
    omega = np.linalg.norm(np.cross(r, v))/np.dot(r, r)
    rho = np.asarray(relative[:3])
    dr = Q@rho
    dv = Q@(relative[3:] + np.cross([0., 0., omega], rho))
    return np.r_[r+dr, v+dv]


def acceleration(r, use_j2=False, *, pole=None):
    """Return inertial acceleration, with optional J2 axis in the state frame."""
    norm = np.linalg.norm(r)
    a = -MU*r/norm**3
    if use_j2:
        f = 1.5*J2*MU*R_E**2/norm**5
        if pole is None:
            x, y, z = r
            q = 5*z*z/norm**2
            a += f*np.array([x*(q-1), y*(q-1), z*(q-3)])
        else:
            pole = np.asarray(pole, dtype=float)
            if pole.shape != (3,):
                raise ValueError("The J2 pole must have three components")
            pole_norm = np.linalg.norm(pole)
            if not np.isfinite(pole_norm) or pole_norm == 0:
                raise ValueError("The J2 pole must be finite and nonzero")
            axis = pole/pole_norm
            z = np.dot(r, axis)
            q = 5*z*z/norm**2
            a += f*((q-1)*r - 2*z*axis)
    return a


def inertial_rhs(t, state, use_j2=False, j2_pole=None):
    pole = j2_pole(t) if use_j2 and j2_pole is not None else None
    return np.r_[state[3:], acceleration(state[:3], use_j2, pole=pole)]


def propagate_eci(t, state, use_j2=False, *, j2_pole=None):
    """Propagate a Cartesian SI state. The optional pole callable takes seconds."""
    if j2_pole is not None and not use_j2:
        raise ValueError("Enable J2 to supply a pole history")
    sol = solve_ivp(inertial_rhs, (t[0], t[-1]), state, args=(use_j2, j2_pole),
                    t_eval=t, method="DOP853", rtol=2e-12, atol=1e-8)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y.T


def relative_positions(chief_history, deputy_history):
    """Project all relative positions into the instantaneous chief RTN frame."""
    c, d = np.asarray(chief_history), np.asarray(deputy_history)
    if c.shape != d.shape or c.ndim != 2 or c.shape[1] != 6:
        raise ValueError("Chief and deputy histories must have matching (N, 6) shapes")
    r, v = c[:, :3], c[:, 3:]
    R = r/np.linalg.norm(r, axis=1, keepdims=True)
    h = np.cross(r, v)
    N = h/np.linalg.norm(h, axis=1, keepdims=True)
    T = np.cross(N, R)
    dr = d[:, :3]-r
    return np.column_stack([np.einsum("ij,ij->i", dr, axis) for axis in (R,T,N)])


def nonlinear_relative(t, altitude_m, inclination_deg, initial, use_j2=False, *, j2_pole=None):
    chief = chief_initial(altitude_m, inclination_deg)
    deputy = deputy_initial(chief, initial)
    c = propagate_eci(t, chief, use_j2, j2_pole=j2_pole)
    d = propagate_eci(t, deputy, use_j2, j2_pole=j2_pole)
    return relative_positions(c, d), c, d
