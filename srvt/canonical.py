"""Canonical flat front for g_ref (spec Section 5, Normalisation; V3).

Normalised units (l_D = 1). Domain [0, W] x [0, H] = 8 x 8, no-flux edges. Parallel vessel centre
lines at x = (k + 1/2) s, s = 0.5 l_D, from y = 0 to the front y_f = 4. Probes 0.2 l_D ahead of each
tip. g = median probe gradient l_D |grad phi| (phi = 1 - w0 at Pi = 0).
"""
from __future__ import annotations

import numpy as np

W = H = 8.0
SPACING = 0.5
Y_FRONT = 4.0
PROBE = 0.2


def front_lines(W=W, spacing=SPACING, y_front=Y_FRONT):
    xs = (np.arange(int(round(W / spacing))) + 0.5) * spacing
    lines = [np.c_[np.full(2, x), [0.0, y_front]] for x in xs]
    probes = np.c_[xs, np.full(len(xs), y_front + PROBE)]
    return lines, probes


def probe_gradient(mesh, phi, probes):
    g = mesh.interp_vec(mesh.vertex_grad(phi), probes)
    return np.linalg.norm(g, axis=1)


def g_canonical(mesh, solver, c, Pi, probes, x0=None):
    phi = 1.0 - solver.w0(c) if Pi == 0 else solver.phi(c, Pi, x0=x0)
    return float(np.median(probe_gradient(mesh, phi, probes))), phi
