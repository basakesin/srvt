"""Frozen Pi-invariant value rules used in V9 and later simulations."""
from __future__ import annotations
import numpy as np


def migration_inhibition(w_tilde, w_m: float = 0.0581, k_xi: float = 0.00774):
    w = np.asarray(w_tilde, dtype=float)
    return np.where(w < w_m, 1.0, np.exp(-(w-w_m)/k_xi))


def demand_from_w0(w_tilde):
    return 1.0 - np.asarray(w_tilde, dtype=float)
