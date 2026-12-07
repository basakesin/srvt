import numpy as np

from srvt_v3.circular import sample_von_mises_increment, unit_vectors
from srvt_v3.geometry import sphere_exp, tangent_step_then_project


def test_kappa_zero_has_no_detectable_drift():
    rng = np.random.default_rng(20261017)
    n = 100_000
    theta = sample_von_mises_increment(rng, 0.0, size=n)
    v = unit_vectors(theta)
    mean = v.mean(axis=0)
    # For each component Var(cos theta)=Var(sin theta)=1/2 under uniformity.
    se = np.sqrt(0.5 / n)
    assert abs(mean[0]) < 3.0 * se
    assert abs(mean[1]) < 3.0 * se


def test_projected_tangent_step_close_to_sphere_exp():
    radius = 8.0
    x = np.array([0.0, 0.0, radius])
    # Max frozen probe is 0.2*ell_D; ell_D prior upper bound 2 mm => 0.4 mm.
    for s in (0.05, 0.10, 0.20, 0.40):
        d = np.array([s, 0.0, 0.0])
        exact = sphere_exp(x, d, radius)
        approx = tangent_step_then_project(x, d, radius)
        assert np.linalg.norm(exact - approx) < 1e-3
