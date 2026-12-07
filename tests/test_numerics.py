"""Unit tests for mesh, field, deposition, canonical front and support front (v3.0.2 numerics)."""
import numpy as np
import pytest

from srvt import mesh as ME, field as F, deposition as D, canonical as C, support as SU


@pytest.fixture(scope='module')
def cap():
    return ME.cap_blue(8.0, np.deg2rad(40.0), 0.15, seed=3)


def test_cap_mesh(cap):
    assert abs(cap.edge_len.mean() / 0.15 - 1) < 0.04
    assert np.allclose(np.linalg.norm(cap.X, axis=1), 8.0)
    a, b, c = (cap.X[cap.tri[:, k]] for k in range(3))
    assert np.all(np.einsum('ij,ij->i', np.cross(b - a, c - a), a) > 0)          # outward, no flips
    area = 2 * np.pi * 64 * (1 - np.cos(np.deg2rad(40)))
    assert abs(cap.m.sum() / area - 1) < 2e-3
    assert abs(cap.K @ np.ones(cap.n)).max() < 1e-10                             # constants in kernel


def test_field_identity_and_limits(cap):
    rng = np.random.default_rng(0)
    c = np.clip(rng.random(cap.n) - 0.7, 0, 1)
    fs = F.FieldSolver(cap, 0.438, rtol=1e-12)
    for Pi in (0.0, 3.0, 1e3):
        assert np.abs(fs.phi(c, Pi) - (1 - fs.w(c, Pi))).max() < 1e-8
    c0 = np.zeros(cap.n)
    assert np.allclose(fs.phi(c0, 10.0), 1.0, atol=1e-9)                          # no vessels: phi = 1


def test_deposition_normalisation():
    M = ME.rect_regular(2.0, 2.0, 0.01)
    line = [np.array([[0.2, 1.0], [1.8, 1.0]])]
    c, clip = D.deposit(M, line, 0.1, 0.15, return_clip=True)
    inner = (M.X[:, 0] > 0.5) & (M.X[:, 0] < 1.5)
    assert abs((c * M.m)[inner].sum() / 1.0 / 0.1 - 1) < 0.01                     # w_eff = w_V
    assert clip == 0.0


def test_canonical_g0():
    M = ME.rect_regular(C.W, C.H, 0.05)
    lines, probes = C.front_lines()
    c = D.deposit(M, lines, 0.1, 0.1507)
    g, _ = C.g_canonical(M, F.FieldSolver(M, 1.0), c, 0.0, probes)
    assert abs(g / 0.1 - 0.832) < 0.01                                          # V3 record 0.832 delta_V


def test_support_stepping_equals_fpp(cap):
    seeds = np.linalg.norm(cap.X[:, :2], axis=1) < 0.5
    rng = np.random.default_rng(1)
    E = rng.exponential(size=cap.n)
    r = 0.3 / (2.81 * cap.vertex_edge_len) * (1 + 0.5 * rng.random(cap.n))
    T = SU.fpp_static(cap, seeds, r, E)
    for dt in (0.01, 0.137):
        fr = SU.SupportFront(cap, seeds, None, E=E)
        t = 0.0
        while t < 4.0:
            fr.step(t, dt, lambda idx: r[idx]); t += dt
        done = T < t - 1e-9
        assert np.array_equal(np.isfinite(fr.T), done)
        assert np.abs(fr.T[done] - T[done]).max() < 1e-9                            # no dt dependence


def test_point_outside_mesh_is_not_silent():
    M = ME.rect_regular(1.0, 1.0, 0.1)
    V = np.ones((M.n, 3))
    P = np.array([[0.5, 0.5], [1.5, 0.5]])
    with pytest.raises(ValueError):
        M.interp_vec(V, P)
    out = M.interp_vec(V, P, outside='nan')
    assert np.allclose(out[0], 1.0) and np.all(np.isnan(out[1]))
