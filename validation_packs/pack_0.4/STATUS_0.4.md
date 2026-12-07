# SRVT v3 validation pack 0.4 — status

**Frozen specification:** unchanged. `SPEC_LOCKED.md` remains the source of truth.

## New in 0.4

| Item | Result | Decision |
|---|---|---|
| Automated tests | **15/15 pass** | Core verification code remains internally consistent after adding V0 reference helpers. |
| V0 disc–fovea geometry | Literature lock drafted | Canonical `d_DF = 4.40 mm`; geometry sensitivity ±0.40 mm. Supported by infant in-vivo measurements. |
| V0 axial-length references | Tabulated | O'Brien/Clark 1994 serial no-ROP curve and Kaushik 2026 no-ROP growth template agree on rapid near-linear growth over the ROP-screening window. Used as external geometry references, not patient-specific estimates. |
| V0 peripheral retinal growth | Human histology trajectory extracted | Human prenatal horizontal-retina data directly support a relatively stable central segment with continued peripheral elongation. Relative growth is tabulated; absolute histology scale is not used as in-vivo calibration. |
| V0 PanoCam Pro | Provisional device record added | Nominal 130° wide-field, 13 MP, DICOM compatible; published 130° PanoCam PRO ROP images 4160×3120 px. Local lens/export confirmation still required. |
| V0 overall | **PARTIAL — not PASS** | `R(t)`, `r_c`, sigma transition width, and the numerical `S(t)/L_ora/Theta_ora` table still need closure. `P_device` remains Phase −1 calibrated. |

## Why V0 is not yet marked PASS

Direct posterior-retinal radius-of-curvature measurements in ROP-screened preterm infants were not found. Fetal MRI globe diameter and postnatal preterm axial length constrain plausible geometry but are not the same anatomical quantity. The pack therefore does **not** silently set `R(t)=AL/2` or `OD/2`.

Likewise, `r_c` and the width of `sigma(r)` are implementation constants that must be derived from the observed stability of the central retina and the human peripheral-growth trajectory. They are not directly measured biological variables and will not be presented as such.

## Files added

- `V0_LITERATURE_LOCK_DRAFT.md`
- `results/v0/V0_axial_length_reference.csv`
- `results/v0/V0_retinal_growth_reference.csv`
- `results/v0/V0_device_panocam_pro.csv`
- `results/v0/V0_status.json`
- `srvt_v3/biometry_v0.py`
- `tests/test_v0_biometry.py`

## Next work

1. Derive a transparent candidate `R(t)` mapping and compare at least two defensible choices rather than assuming one.
2. Pre-specify a small `(r_c, sigma-width)` geometry grid and choose the fixed pair that preserves central-disc geometry while matching the relative human peripheral-growth curve.
3. From that fixed pair, tabulate `S(t)`, `L_ora(t)`, and `Theta_ora(t)` from PMA 15–40.
4. Re-run production-geometry V1/V2/V4.
5. Keep local PanoCam export/lens metadata pending until supplied by the user.
