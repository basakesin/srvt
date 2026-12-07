import numpy as np

from srvt_v3.branching import branch_probability


def test_hazard_compounds_consistently_across_step_size():
    lam = 0.286
    h = 0.73
    dt = 0.21 / 24.0
    p1 = branch_probability(lam, h, dt)
    p_half = branch_probability(lam, h, dt / 2.0)
    # Survival over two half steps must equal survival over one full step.
    assert np.isclose(1.0 - p1, (1.0 - p_half) ** 2, rtol=1e-13, atol=1e-15)
