"""Canonical planar-front utilities for frozen V2/V3 verification.

All coordinates are nondimensionalised by ell_D, so ell_D=1 in this module.
The front consists of parallel vessel tracks advancing in +x.  A single central
track may protrude by a prescribed amount.  Probe gradients are sampled ahead
of each track tip, exactly matching the frozen g_ref construction concept.

This module is verification-only; it is not the production spherical solver.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .field_planar import solve_phi, exchange_pi_from_bi


@dataclass(frozen=True)
class FrontGrid:
    x: np.ndarray
    y: np.ndarray
    h: float


def make_grid(h: float = 0.05, x_back: float = 2.5, x_ahead: float = 2.5,
              y_half: float = 2.0) -> FrontGrid:
    if h <= 0:
        raise ValueError("h must be positive")
    # linspace avoids accumulated arange error and guarantees x=0,y=0 when ratios are integral.
    nx = int(round((x_back + x_ahead) / h)) + 1
    ny = int(round((2 * y_half) / h)) + 1
    x = np.linspace(-x_back, x_ahead, nx)
    y = np.linspace(-y_half, y_half, ny)
    return FrontGrid(x=x, y=y, h=float(x[1]-x[0]))


def track_centres(y_half: float, spacing: float) -> np.ndarray:
    # Keep tracks at least one spacing from the outer boundary; central track included.
    kmax = int(np.floor((y_half - spacing) / spacing))
    return spacing * np.arange(-kmax, kmax + 1, dtype=float)


def _periodic_distance(y: np.ndarray, y0: float, period: float) -> np.ndarray:
    d = np.abs(y - y0)
    return np.minimum(d, period - d)


def vessel_fraction(
    grid: FrontGrid,
    *,
    spacing: float = 0.5,
    delta_v: float = 0.05,
    representation: str = "strip",
    gaussian_sigma: float | None = None,
    protrusion: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rasterise parallel tracks as *cell area fractions*.

    Sub-grid support widths are represented by exact transverse cell averages,
    rather than by centre-point thresholding. This is essential for V2: the
    integral w_eff must remain physical when h changes.  Gaussian centrelines
    are likewise integrated across each cell using the error function.
    """
    from scipy.special import erf
    if spacing <= 0 or delta_v <= 0:
        raise ValueError("spacing and delta_v must be positive")
    x, y, h = grid.x, grid.y, grid.h
    centres = track_centres(max(abs(y[0]), abs(y[-1])), spacing)
    tips = np.zeros_like(centres)
    tips[np.argmin(np.abs(centres))] = protrusion
    c = np.zeros((len(y), len(x)), dtype=float)

    # Cell bounds around node-centred samples. Boundary clipping is immaterial
    # because tracks are deliberately kept away from the y boundaries.
    ylo = y - h/2.0
    yhi = y + h/2.0
    xlo = x - h/2.0
    xhi = x + h/2.0

    for yc, xtip in zip(centres, tips):
        # Fraction of each x cell that lies behind the tip endpoint.
        fx = np.clip((xtip - xlo)/h, 0.0, 1.0)
        if representation == "strip":
            slo, shi = yc-delta_v/2.0, yc+delta_v/2.0
            overlap = np.maximum(0.0, np.minimum(yhi, shi)-np.maximum(ylo, slo))
            fy = overlap/h
        elif representation == "gaussian":
            sigma = gaussian_sigma if gaussian_sigma is not None else 0.6 * delta_v
            if sigma <= 0:
                raise ValueError("gaussian_sigma must be positive")
            # Cross-section f(y) has integral delta_v; fy is its cell average.
            zhi=(yhi-yc)/(np.sqrt(2.0)*sigma)
            zlo=(ylo-yc)/(np.sqrt(2.0)*sigma)
            integral = 0.5*delta_v*(erf(zhi)-erf(zlo))
            fy = integral/h
        else:
            raise ValueError("representation must be 'strip' or 'gaussian'")
        c += fy[:,None]*fx[None,:]
    return np.clip(c, 0.0, 1.0), centres, tips


def gradient_field(phi: np.ndarray, grid: FrontGrid) -> tuple[np.ndarray, np.ndarray]:
    # np.gradient returns d/dy then d/dx for a (y,x) array.
    gy, gx = np.gradient(phi, grid.y, grid.x, edge_order=2)
    return gx, gy


def sample_probe_gradients(phi: np.ndarray, grid: FrontGrid, centres: np.ndarray,
                           tips: np.ndarray, probe: float = 0.2) -> np.ndarray:
    gx, gy = gradient_field(phi, grid)
    fx = RegularGridInterpolator((grid.y, grid.x), gx, bounds_error=True)
    fy = RegularGridInterpolator((grid.y, grid.x), gy, bounds_error=True)
    pts = np.column_stack((centres, tips + probe))
    gxx = fx(pts)
    gyy = fy(pts)
    return np.sqrt(gxx*gxx + gyy*gyy)


def canonical_gref(
    *,
    pi: float,
    delta_v: float,
    h: float = 0.05,
    representation: str = "strip",
    spacing: float = 0.5,
    probe: float = 0.2,
    gaussian_sigma: float | None = None,
) -> float:
    grid = make_grid(h=h)
    c, centres, tips = vessel_fraction(
        grid, spacing=spacing, delta_v=delta_v, representation=representation,
        gaussian_sigma=gaussian_sigma, protrusion=0.0,
    )
    phi = solve_phi(c, ell_d=1.0, pi=pi, h=grid.h)
    g = sample_probe_gradients(phi, grid, centres, tips, probe=probe)
    # Remove the outermost tracks to minimise finite-y boundary effects.
    if g.size >= 5:
        g = g[1:-1]
    return float(np.median(g))


def stability_ratio(
    *,
    bi: float,
    delta_v: float,
    h: float = 0.05,
    representation: str = "strip",
    spacing: float = 0.5,
    probe: float = 0.2,
    protrusion: float = 0.25,
    gaussian_sigma: float | None = None,
) -> float:
    pi = exchange_pi_from_bi(bi, delta_v)
    grid = make_grid(h=h)
    c, centres, tips = vessel_fraction(
        grid, spacing=spacing, delta_v=delta_v, representation=representation,
        gaussian_sigma=gaussian_sigma, protrusion=protrusion,
    )
    phi = solve_phi(c, ell_d=1.0, pi=pi, h=grid.h)
    g = sample_probe_gradients(phi, grid, centres, tips, probe=probe)
    ic = int(np.argmin(np.abs(centres)))
    mask = np.ones_like(g, dtype=bool)
    mask[ic] = False
    if g.size >= 5:
        mask[0] = False
        mask[-1] = False
    baseline = float(np.median(g[mask]))
    return float(g[ic] / baseline)


def find_crossover_bi(bis: np.ndarray, ratios: np.ndarray) -> float | None:
    """Log-Bi interpolation of R=1; returns None if the supplied sweep does not cross."""
    bis = np.asarray(bis, dtype=float)
    ratios = np.asarray(ratios, dtype=float)
    order = np.argsort(bis)
    bis, ratios = bis[order], ratios[order]
    q = ratios - 1.0
    exact = np.flatnonzero(np.isclose(q, 0.0, atol=1e-12))
    if exact.size:
        return float(bis[exact[0]])
    idx = np.flatnonzero(q[:-1] * q[1:] < 0)
    if not idx.size:
        return None
    i = int(idx[0])
    x0, x1 = np.log10(bis[i]), np.log10(bis[i+1])
    y0, y1 = q[i], q[i+1]
    x = x0 + (0.0-y0)*(x1-x0)/(y1-y0)
    return float(10.0**x)
