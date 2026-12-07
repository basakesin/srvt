"""Branch hazard/value-rule helpers from frozen section 5."""
from __future__ import annotations

import numpy as np


def sigmoid_demand(d: np.ndarray | float, d_c: float = 0.9419, k_b: float = 439.0):
    d = np.asarray(d, dtype=float)
    z = np.clip(k_b * (d - d_c), -700.0, 700.0)
    return 1.0 / (1.0 + np.exp(-z))


def branch_probability(lam_per_day: float, h: np.ndarray | float, dt_days: float):
    if lam_per_day < 0 or dt_days < 0:
        raise ValueError("hazard and dt must be non-negative")
    h = np.asarray(h, dtype=float)
    return 1.0 - np.exp(-lam_per_day * h * dt_days)
