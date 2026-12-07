import numpy as np
from srvt_v3.biometry_v0 import (
    D_DF_MM,
    PANOCAM_PRO,
    axial_length_obrien_1994,
    axial_length_kaushik_2026,
    mean_fovea_to_edge_histology,
    relative_peripheral_growth,
)


def test_v0_axial_length_references_reproduce_published_anchors():
    assert np.isclose(axial_length_obrien_1994(33), 15.38)
    assert np.isclose(axial_length_obrien_1994(41), 16.82)  # linearized 0.18/wk reference
    assert np.isclose(axial_length_kaushik_2026(40), 16.32)


def test_v0_retinal_growth_reference_is_positive_and_late_gestation_increases():
    vals = mean_fovea_to_edge_histology(np.array([25.5, 36.0, 40.5]))
    assert np.all(np.isfinite(vals))
    assert np.all(vals > 0)
    assert vals[0] < vals[1] < vals[2]
    assert np.isclose(relative_peripheral_growth(15.0), 1.0)


def test_v0_provisional_device_metadata():
    assert np.isclose(D_DF_MM, 4.40)
    assert PANOCAM_PRO["nominal_fov_deg"] == 130.0
    assert PANOCAM_PRO["published_widefield_size_px"] == (4160, 3120)
