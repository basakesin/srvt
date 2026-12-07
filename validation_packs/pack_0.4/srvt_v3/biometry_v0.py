"""V0 literature-backed geometry helpers.

These functions are *reference curves* for V0 verification.  They do not amend the
frozen mechanism and they deliberately keep unresolved geometric choices (R(t),
r_c, sigma width) out of the code until they are explicitly closed in v3.0.2.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

# Canonical in-vivo central geometry reference.
D_DF_MM = 4.40
D_DF_SENSITIVITY_MM = 0.40

# PanoCam Pro provisional device metadata.  Local export confirmation remains pending.
PANOCAM_PRO = {
    "nominal_fov_deg": 130.0,
    "maxmag_fov_deg": 70.0,
    "sensor_megapixels": 13.0,
    "published_widefield_size_px": (4160, 3120),
    "dicom_compatible": True,
}


def axial_length_obrien_1994(pma_week):
    """Serial no-ROP preterm reference: 15.38 mm at 33 w, +0.18 mm/week."""
    x = np.asarray(pma_week, dtype=float)
    return 15.38 + 0.18 * (x - 33.0)


def axial_length_kaushik_2026(pma_week):
    """Prospective no-ROP preterm growth-template reference."""
    x = np.asarray(pma_week, dtype=float)
    return 9.92 + 0.16 * x


# Human prenatal retinal histology age-group averages from the late-fetal growth table.
_RETINAL_AGE_W = np.array([15.0, 18.0, 21.0, 25.5, 36.0, 40.5], dtype=float)
_NASAL_ON_EDGE = np.array([5.97, 7.66, 8.46, 11.97, 12.95, 14.04], dtype=float)
_HIST_ON_FOVEA = np.array([3.55, 3.77, 4.28, 3.65, 3.16, 3.02], dtype=float)
_TEMP_FOVEA_EDGE = np.array([7.17, 9.01, 8.18, 12.64, 14.41, 15.83], dtype=float)
_MEAN_FOVEA_EDGE = 0.5 * ((_NASAL_ON_EDGE + _HIST_ON_FOVEA) + _TEMP_FOVEA_EDGE)
_RETINAL_RADIUS_PCHIP = PchipInterpolator(_RETINAL_AGE_W, _MEAN_FOVEA_EDGE, extrapolate=False)


def mean_fovea_to_edge_histology(pma_week):
    """Relative-growth reference only; absolute histology scale is not an in-vivo calibration."""
    x = np.asarray(pma_week, dtype=float)
    return _RETINAL_RADIUS_PCHIP(x)


def relative_peripheral_growth(pma_week, reference_week=15.0):
    """Dimensionless human retinal growth trajectory relative to a chosen reference week."""
    num = mean_fovea_to_edge_histology(pma_week)
    den = float(mean_fovea_to_edge_histology(reference_week))
    return num / den
