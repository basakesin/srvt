import numpy as np

from srvt_v3.field_planar import solve_phi, solve_w, solve_w0


def vessel_strip(n=41):
    c = np.zeros((n, n), dtype=float)
    c[:, n // 2 - 1 : n // 2 + 2] = 1.0
    return c


def test_phi_equals_one_minus_w():
    c = vessel_strip()
    h = 0.05
    ell = 0.5
    for pi in (0.01, 30.0, 3000.0):
        phi = solve_phi(c, ell, pi, h)
        w = solve_w(c, ell, pi, h)
        assert np.max(np.abs(phi - (1.0 - w))) < 1e-10


def test_pi_zero_matches_w0():
    c = vessel_strip()
    h = 0.05
    ell = 0.5
    w = solve_w(c, ell, 0.0, h)
    w0 = solve_w0(c, ell, h)
    assert np.max(np.abs(w - w0)) < 1e-12
