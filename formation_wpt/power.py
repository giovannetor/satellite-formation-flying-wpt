"""Illustrative Gaussian-beam capture and fixed-boresight geometry proxy."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class OpticalModel:
    optical_power_w: float = 100.0
    beam_waist_m: float = 0.025
    divergence_rad: float = 0.0005  # effective far-field 1/e^2 radius half-angle
    receiver_radius_m: float = 0.04
    conversion_efficiency: float = 0.35
    max_angle_deg: float = 20.0
    max_range_m: float = 350.0
    min_range_m: float = 100.0


def evaluate(rtn, cfg=OpticalModel()):
    """Chief +T and deputy -T boresights assumed parallel in chief RTN.

    Ideal centered beam (steered to target), cos^2 off-axis proxy for
    aggregate geometric efficiency, not a physical pointing error model.
    No eclipse, atmosphere, thermal, jitter or real steering dynamics.
    """
    rtn = np.asarray(rtn)
    distance = np.linalg.norm(rtn, axis=1)
    cos_angle = np.divide(rtn[:, 1], distance, out=np.zeros_like(distance), where=distance>0)
    angle = np.rad2deg(np.arccos(np.clip(cos_angle, -1, 1)))
    w = np.hypot(cfg.beam_waist_m, cfg.divergence_rad*distance)
    capture = -np.expm1(-2*(cfg.receiver_radius_m/w)**2)
    ideal = cfg.optical_power_w*cfg.conversion_efficiency*capture
    proxy = ideal*np.maximum(cos_angle, 0)**2
    active = ((distance >= cfg.min_range_m) & (distance <= cfg.max_range_m)
              & (angle <= cfg.max_angle_deg))
    return {"distance_m": distance, "angle_deg": angle, "beam_radius_m": w,
            "capture_fraction": capture, "proxy_w": proxy,
            "active": active, "received_w": np.where(active, proxy, 0.)}


def metrics(t, result):
    # Trapezoidal quadrature; sampled threshold crossings are approximate.
    t = np.asarray(t)
    dt = np.diff(t)
    def integral(a):
        a = np.asarray(a, dtype=float)
        return float(np.sum(dt*(a[:-1]+a[1:])/2))
    duration = t[-1]-t[0]
    return {"min_range_m": float(np.min(result["distance_m"])),
            "max_range_m": float(np.max(result["distance_m"])),
            "max_angle_deg": float(np.max(result["angle_deg"])),
            "duty_fraction": integral(result["active"])/duration,
            "energy_wh": integral(result["received_w"])/3600,
            "mean_received_w": integral(result["received_w"])/duration}


def access_windows(t, active):
    """Approximate intervals by midpoint interpolation of sampled gate transitions."""
    t, active = np.asarray(t, dtype=float), np.asarray(active, dtype=bool)
    if len(t) != len(active) or len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("Time and activity must share a strictly increasing grid")
    windows = []
    start = float(t[0]) if active[0] else None
    for i in np.flatnonzero(active[1:] != active[:-1]):
        crossing = float((t[i]+t[i+1])/2)
        if active[i+1]:
            start = crossing
        else:
            windows.append((start, crossing))
            start = None
    if active[-1]:
        windows.append((start, float(t[-1])))
    return windows
