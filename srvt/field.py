"""Guidance field phi and regulatory field w (spec Section 5).

    l_D^2 (-Lap) phi + (1 + Pi c_V) phi = 1 - c_V,     l_D^2 (-Lap) w + (1 + Pi c_V) w = (1 + Pi) c_V
so phi = 1 - w exactly; w0 = w at Pi = 0. P1 finite elements on the physical surface mesh with the
cotangent stiffness K and lumped mass M; natural (no-flux) boundary. Solved by conjugate gradients
preconditioned with smoothed-aggregation AMG (pyamg), warm-started when x0 is given.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp


class FieldSolver:
    def __init__(self, mesh, ell_D, rtol=1e-9):
        self.M, self.lD, self.rtol = mesh, float(ell_D), rtol
        self.L = (self.lD ** 2) * mesh.K
        self.last_iterations = None

    def _solve(self, c, Pi, b, x0=None):
        import pyamg
        A = (self.L + sp.diags(self.M.m * (1.0 + Pi * c))).tocsr()
        ml = pyamg.smoothed_aggregation_solver(A, symmetry='symmetric', max_coarse=500)
        res = []
        x = ml.solve(b, x0=x0, tol=self.rtol, accel='cg', residuals=res, maxiter=500)
        self.last_iterations = len(res) - 1
        return x

    def phi(self, c, Pi, x0=None):
        c = np.asarray(c, float)
        return self._solve(c, Pi, self.M.m * (1.0 - c), x0)

    def w(self, c, Pi, x0=None):
        c = np.asarray(c, float)
        return self._solve(c, Pi, self.M.m * (1.0 + Pi) * c, x0)

    def w0(self, c, x0=None):
        return self.w(c, 0.0, x0)
