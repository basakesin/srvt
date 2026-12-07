import numpy as np
from srvt_v3.canonical_front import canonical_gref, stability_ratio


def test_gref_positive_and_finite():
    for pi in (0.0, 1.0, 100.0):
        g=canonical_gref(pi=pi,delta_v=0.05,h=0.1)
        assert np.isfinite(g) and g>0


def test_source_and_absorber_have_opposite_stability_at_spacing_half():
    # Broad qualitative invariant from frozen Appendix A2; exact crossover is handled by V2 script.
    r_source=stability_ratio(bi=1e-3,delta_v=0.05,h=0.1,probe=0.2)
    r_abs=stability_ratio(bi=100.0,delta_v=0.05,h=0.1,probe=0.2)
    assert r_source < 1.0
    assert r_abs > 1.0
