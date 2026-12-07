"""Planar finite-difference verification utilities for V1–V3.

These functions are verification tools, not the production spherical P1-FEM solver.
The production solver is introduced in V8. Natural graph-boundary treatment implements
zero normal flux at the outer rectangular boundary.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def neumann_graph_laplacian(ny: int, nx: int, h: float) -> sp.csr_matrix:
    """Return a symmetric graph discretisation of -Δ with natural no-flux boundary."""
    n = ny * nx
    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    invh2 = 1.0 / (h * h)

    def add_edge(a: int, b: int) -> None:
        rows.extend((a, b, a, b))
        cols.extend((a, b, b, a))
        data.extend((invh2, invh2, -invh2, -invh2))

    for iy in range(ny):
        for ix in range(nx):
            a = iy * nx + ix
            if ix + 1 < nx:
                add_edge(a, a + 1)
            if iy + 1 < ny:
                add_edge(a, a + nx)
    return sp.coo_matrix((data, (rows, cols)), shape=(n, n)).tocsr()


def _operator(c_v: np.ndarray, ell_d: float, pi: float, h: float) -> sp.csr_matrix:
    c = np.asarray(c_v, dtype=float)
    if c.ndim != 2:
        raise ValueError("c_v must be 2-D")
    if ell_d <= 0 or h <= 0 or pi < 0:
        raise ValueError("Require ell_d>0, h>0 and pi>=0")
    if np.nanmin(c) < 0 or np.nanmax(c) > 1:
        raise ValueError("c_v must lie in [0,1]")
    L = neumann_graph_laplacian(*c.shape, h=h)
    diag = 1.0 + pi * c.ravel()
    return ell_d * ell_d * L + sp.diags(diag, format="csr")


def solve_phi(c_v: np.ndarray, ell_d: float, pi: float, h: float) -> np.ndarray:
    """Solve -ell_D^2 Δφ + (1+Π cV)φ = 1-cV."""
    c = np.asarray(c_v, dtype=float)
    A = _operator(c, ell_d, pi, h)
    rhs = (1.0 - c).ravel()
    return spla.spsolve(A, rhs).reshape(c.shape)


def solve_w(c_v: np.ndarray, ell_d: float, pi: float, h: float) -> np.ndarray:
    """Equivalent w equation; φ = 1-w should hold numerically."""
    c = np.asarray(c_v, dtype=float)
    A = _operator(c, ell_d, pi, h)
    rhs = ((1.0 + pi) * c).ravel()
    return spla.spsolve(A, rhs).reshape(c.shape)


def solve_w0(c_v: np.ndarray, ell_d: float, h: float) -> np.ndarray:
    """Π-invariant value field: -ell_D^2 Δw0 + w0 = cV."""
    c = np.asarray(c_v, dtype=float)
    A = _operator(c, ell_d, 0.0, h)
    return spla.spsolve(A, c.ravel()).reshape(c.shape)


def solve_dirichlet_absorber(c_v: np.ndarray, ell_d: float, h: float, vessel_threshold: float = 0.5) -> np.ndarray:
    """Reference absorbing-vessel solution: φ=0 on vessel cells, no-flux outer edge."""
    c = np.asarray(c_v, dtype=float)
    vessel = c >= vessel_threshold
    tissue = ~vessel
    L = neumann_graph_laplacian(*c.shape, h=h)
    ids = np.flatnonzero(tissue.ravel())
    A = ell_d * ell_d * L[ids][:, ids] + sp.eye(len(ids), format="csr")
    rhs = np.ones(len(ids))
    out = np.zeros(c.size, dtype=float)
    out[ids] = spla.spsolve(A, rhs)
    return out.reshape(c.shape)


def exchange_pi_from_bi(bi: float, delta_v: float) -> float:
    """Π = 2 Bi / δV, with δV = w_eff/ell_D."""
    if bi < 0 or delta_v <= 0:
        raise ValueError("Require Bi>=0 and delta_v>0")
    return 2.0 * bi / delta_v


def bi_from_pi(pi: float, delta_v: float) -> float:
    if pi < 0 or delta_v <= 0:
        raise ValueError("Require pi>=0 and delta_v>0")
    return 0.5 * pi * delta_v
