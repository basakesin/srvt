"""
srvt.geodesic — displacements on the retinal surface (spec Section 5, "Geodesic steps").

Sphere of radius R centred at the origin; points X (k, 3) with |X| = R; tangent vectors V (k, 3).
exp_step      exact exponential map; returns the end point and the parallel-transported unit heading
transport     parallel transport of tangent vectors along the geodesic of a step
proj_step     tangent step followed by radial projection (the mesh shortcut the spec allows)
turn          rotate unit headings by angles in the tangent plane (right-handed about the outward normal)
heading_step  one persistent-random-walk heading update: transport, then add a von Mises increment
log_map       inverse exponential map at a base point (for tests)
Plane (R = None): the same calls reduce to straight-line steps with unchanged headings.
Zero steps (a stalled tip, |V| = 0): the point stays and the heading is the previous heading U_prev
when given (transport of any W along a zero step is W itself); without U_prev the heading of a zero
step is undefined and returned as the zero vector, never NaN.
"""
import numpy as np


def _norm(V):
    return np.linalg.norm(V, axis=-1)


def tangent_frame(X, R):
    """An orthonormal tangent frame (e1, e2) at each X (any rotation of it is equally valid)."""
    n = X / R
    a = np.where(np.abs(n[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    e1 = np.cross(a, n); e1 /= _norm(e1)[:, None]
    e2 = np.cross(n, e1)
    return e1, e2


def _zero_fill(un, zero, U_prev):
    if zero.any():
        un = un.copy()
        un[zero] = 0.0 if U_prev is None else U_prev[zero]
    return un


def exp_step(X, V, R=None, U_prev=None):
    """Exact Exp_X(V). Returns (X_new, u_new): u_new is the unit heading of the step at X_new
    (the parallel transport of V/|V| along its own geodesic); zero step -> U_prev (or 0)."""
    L = _norm(V)
    zero = L == 0
    u = V / np.where(zero, 1.0, L)[:, None]
    if R is None:
        return X + V, _zero_fill(u, zero, U_prev)
    a = (L / R)[:, None]
    Xn = np.cos(a) * X + R * np.sin(a) * u
    un = -np.sin(a) * X / R + np.cos(a) * u
    return Xn, _zero_fill(un, zero, U_prev)


def transport(X, V, W, R=None):
    """Parallel transport of tangent vectors W at X along the geodesic t -> Exp_X(tV), t in [0, 1]."""
    if R is None:
        return W.copy()
    L = _norm(V)
    zero = L == 0
    u = V / np.where(zero, 1.0, L)[:, None]
    n = X / R
    b = np.cross(n, u)                                  # binormal: constant along the geodesic
    a = (L / R)[:, None]
    un = -np.sin(a) * n + np.cos(a) * u
    wu = np.einsum('ij,ij->i', W, u)[:, None]
    wb = np.einsum('ij,ij->i', W, b)[:, None]
    out = wu * un + wb * b
    if zero.any():
        out[zero] = W[zero]                             # zero step: transport is the identity
    return out


def proj_step(X, V, R=None, U_prev=None):
    """Tangent step then radial projection; heading = old heading projected and renormalised;
    zero step -> U_prev (or 0)."""
    zero = _norm(V) == 0
    if R is None:
        return X + V, _zero_fill(V / np.where(zero, 1.0, _norm(V))[:, None], zero, U_prev)
    Y = X + V
    Xn = R * Y / _norm(Y)[:, None]
    n = Xn / R
    u = V - np.einsum('ij,ij->i', V, n)[:, None] * n
    nu = _norm(u)
    return Xn, _zero_fill(u / np.where(nu == 0, 1.0, nu)[:, None], zero, U_prev)


def turn(X, U, dtheta, R=None):
    """Rotate unit tangent headings U at X by dtheta (radians) about the outward normal."""
    n = np.array([[0.0, 0.0, 1.0]]) if R is None else X / R
    c, s = np.cos(dtheta)[:, None], np.sin(dtheta)[:, None]
    return c * U + s * np.cross(n, U)


def heading_step(X, V_prev, U_prev, kappa, rng, R=None):
    """Persistent random direction (spec Section 5): the previous heading U_prev, defined at the point
    the last step V_prev started from, is parallel-transported to the new position and turned by
    VM(0, kappa). kappa = 0 gives a fresh uniform direction in an orthonormal tangent frame."""
    Xn = exp_step(X, V_prev, R, U_prev)[0]
    k = len(X)
    if kappa == 0:
        th = rng.uniform(-np.pi, np.pi, k)
        if R is None:
            return Xn, np.c_[np.cos(th), np.sin(th), np.zeros(k)]
        e1, e2 = tangent_frame(Xn, R)
        return Xn, np.cos(th)[:, None] * e1 + np.sin(th)[:, None] * e2
    Ut = transport(X, V_prev, U_prev, R)
    return Xn, turn(Xn, Ut, rng.vonmises(0.0, kappa, k), R)


def log_map(B, X, R=None):
    """Log_B(X) for a single base point B (3,) and points X (k, 3)."""
    if R is None:
        return X - B
    b = B / R
    c = np.clip(X @ b / R, -1, 1)
    ang = np.arccos(c)
    T = X / R - c[:, None] * b
    nt = _norm(T)
    return (R * ang / np.maximum(nt, 1e-300))[:, None] * T
