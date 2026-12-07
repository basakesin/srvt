"""Circular direction utilities for V5 and later tip dynamics."""
from __future__ import annotations

import numpy as np
from scipy.special import i0, i1


def sample_von_mises_increment(rng: np.random.Generator, kappa: float, size=None) -> np.ndarray:
    if kappa < 0:
        raise ValueError("kappa must be non-negative")
    return rng.vonmises(mu=0.0, kappa=kappa, size=size)


def circular_persistence(kappa: float) -> float:
    if kappa < 0:
        raise ValueError("kappa must be non-negative")
    if kappa == 0:
        return 0.0
    return float(i1(kappa) / i0(kappa))


def unit_vectors(theta: np.ndarray) -> np.ndarray:
    theta = np.asarray(theta)
    return np.column_stack((np.cos(theta), np.sin(theta)))
