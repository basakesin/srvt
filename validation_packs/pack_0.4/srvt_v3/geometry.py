"""Minimal spherical geometry utilities used by V5.

Production growth geometry/FEM is intentionally not implemented until V0 constants are closed.
"""
from __future__ import annotations

import numpy as np


def sphere_exp(x: np.ndarray, tangent_step: np.ndarray, radius: float) -> np.ndarray:
    """Exponential map on a sphere for a tangent displacement measured in mm."""
    x = np.asarray(x, dtype=float)
    d = np.asarray(tangent_step, dtype=float)
    if radius <= 0:
        raise ValueError("radius must be positive")
    # Ensure numerical tangency.
    d = d - x * (np.dot(x, d) / np.dot(x, x))
    s = np.linalg.norm(d)
    if s == 0:
        return x.copy()
    u = d / s
    return np.cos(s / radius) * x + radius * np.sin(s / radius) * u


def tangent_step_then_project(x: np.ndarray, tangent_step: np.ndarray, radius: float) -> np.ndarray:
    """Implementation approximation allowed by frozen spec: tangent step + radial projection."""
    x = np.asarray(x, dtype=float)
    d = np.asarray(tangent_step, dtype=float)
    d = d - x * (np.dot(x, d) / np.dot(x, x))
    y = x + d
    return radius * y / np.linalg.norm(y)
