"""Vessel centre lines -> area fractions c_V (spec Section 5, v3.0.2).

Compact Wendland C2 kernel W(q) = (1 - q)^4 (4 q + 1), q = |x - s| / r_s < 1, r_s = 0.066 mm,
normalised to the cross-sectional integral w_V: integral over the plane of W = pi r_s^2 / 7, so
c_V(x) = (7 w_V / (pi r_s^2)) * sum over centre lines of integral W(|x - gamma(s)| / r_s) ds,
evaluated at the mesh vertices and capped at 1. The share of clipped mass is returned.
Distances are chordal (Euclidean in R^3); at r_s / R = 0.008 the chord-arc difference is < 1e-5.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

R_S_MM = 0.066
W_V_MM = 0.0438


def wendland_c2(q):
    q = np.asarray(q)
    return np.where(q < 1, (1 - q) ** 4 * (4 * q + 1), 0.0)


def sample_lines(lines, ds):
    """Quadrature points (midpoints) and weights (segment lengths) along polylines."""
    P, w = [], []
    for L in lines:
        L = np.asarray(L, float)
        if L.shape[1] == 2:
            L = np.c_[L, np.zeros(len(L))]
        for a, b in zip(L[:-1], L[1:]):
            seg = np.linalg.norm(b - a)
            k = max(1, int(np.ceil(seg / ds)))
            t = (np.arange(k) + 0.5) / k
            P.append(a + t[:, None] * (b - a)); w.append(np.full(k, seg / k))
    return np.vstack(P), np.concatenate(w)


def deposit(mesh, lines, w_v, r_s, ds=None, return_clip=False):
    ds = r_s / 20 if ds is None else ds
    Q, wq = sample_lines(lines, ds)
    A = 7.0 * w_v / (np.pi * r_s ** 2)
    tree = cKDTree(mesh.X)
    c = np.zeros(mesh.n)
    nb = tree.query_ball_point(Q, r_s)
    for q, ww, idx in zip(Q, wq, nb):
        if idx:
            idx = np.asarray(idx)
            c[idx] += A * ww * wendland_c2(np.linalg.norm(mesh.X[idx] - q, axis=1) / r_s)
    raw_mass = float(np.sum(c * mesh.m))
    cc = np.minimum(c, 1.0)
    clip_share = 1.0 - float(np.sum(cc * mesh.m)) / raw_mass if raw_mass > 0 else 0.0
    return (cc, clip_share) if return_clip else cc
