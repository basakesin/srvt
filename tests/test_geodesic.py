"""V5 kinematics: exact exponential-map steps and the tangent-step-plus-projection error."""
import numpy as np
from srvt import geodesic as GE


def test_exp_step_is_geodesic():
    R = 8.0; rng = np.random.default_rng(0)
    X = rng.normal(size=(200, 3)); X = R * X / np.linalg.norm(X, axis=1)[:, None]
    e1, e2 = GE.tangent_frame(X, R)
    L = rng.uniform(0.001, 0.5, 200); a = rng.uniform(0, 2 * np.pi, 200)
    V = L[:, None] * (np.cos(a)[:, None] * e1 + np.sin(a)[:, None] * e2)
    Xn, u = GE.exp_step(X, V, R)
    assert np.allclose(np.linalg.norm(Xn, axis=1), R)
    d = R * np.arccos(np.clip(np.einsum('ij,ij->i', X, Xn) / R ** 2, -1, 1))
    assert np.allclose(d, L, rtol=1e-9, atol=1e-12)
    assert np.allclose(np.einsum('ij,ij->i', u, Xn), 0, atol=1e-9)              # heading tangent at end


def test_projection_error_formula():
    R = 8.0; X = np.array([[0, 0, R]], float); delta = 0.0438
    V = np.array([[delta, 0, 0]])
    Xe, _ = GE.exp_step(X, V, R)
    Xp = X + V; Xp = R * Xp / np.linalg.norm(Xp)
    err = np.linalg.norm(Xe - Xp)
    assert abs(err / (delta ** 3 / (3 * R ** 2)) - 1) < 0.01


def test_zero_step_keeps_heading():
    R = 8.0; rng = np.random.default_rng(1)
    X = rng.normal(size=(50, 3)); X = R * X / np.linalg.norm(X, axis=1)[:, None]
    e1, e2 = GE.tangent_frame(X, R)
    U = e1.copy(); V = np.zeros_like(X); V[::2] = 0.01 * e2[::2]            # half the tips stall
    for Rr in (R, None):
        Xe, ue = GE.exp_step(X, V, Rr, U_prev=U)
        Xp, up = GE.proj_step(X, V, Rr, U_prev=U)
        Ut = GE.transport(X, V, U, Rr)
        for arr in (ue, up, Ut):
            assert np.all(np.isfinite(arr))
            assert np.allclose(arr[1::2], U[1::2])                          # stalled: previous heading
        assert np.allclose(Xe[1::2], X[1::2]) and np.allclose(Xp[1::2], X[1::2])
    _, u0 = GE.proj_step(X, np.zeros_like(X), R)                             # no U_prev: zero, not NaN
    assert np.all(u0 == 0)
