# SRVT v3 validation pack 0.2 — status

Specification source: `SPEC_LOCKED.md` (SRVT v3.0.1 frozen theoretical specification).
No frozen mechanism or gate was changed in this pack.

## Completed in 0.2

| Item | Result | Interpretation |
|---|---|---|
| Unit tests | 7/7 pass | Core field identity, hazard compounding, circular direction, sphere-step and canonical-front invariants pass. |
| V1 planar identity/limits | PASS (planar arm) | `phi=1-w` error <=1.8e-14; additive-limit error 1.21e-4; absorber-limit error 9.40e-4. Formal V1 still awaits spherical P1-FEM and ora boundary sensitivity. |
| V2 planar Bi pre-check | PASS | Across h/ellD = 0.05 and 0.025, strip/Gaussian representations, and deltaV = 0.025/0.05/0.10, Bi_c = 1.882–2.010; full range / median = 6.6%, within the frozen 15% criterion. Formal V2 still awaits the spherical production/validation grids. |
| V3 planar g_ref table | COMPLETE (pre-production) | 21 Pi values (including 0) x 8 deltaV values at h/ellD=0.05. At MY-fixed deltaV=0.1, g_ref(Pi=0)=0.07757 and the frozen beta mapping gives v0=0.5515 mm/day; beta is recovered exactly by construction. Production V3 remains tied to V8 solver equivalence. |
| V5 | PASS | 10,000 field-free tips: mean x/y displacement 0.55/0.57 SE from zero; kappa=0 uniformity KS p=0.29; max tangent-projection vs sphere-Exp error 3.33e-4 mm <1e-3. |
| MY-fixed code | CLEAN-ROOM IMPLEMENTED | Independent implementation from frozen equations/constants; no supplementary code imported. |
| MY-fixed smoke | PASS | 512^2, 1000-step run completed in 2.8 s; FAZ support remained zero; oxygen finite; network grew and branched. This is not V6. |

## Important implementation finding

V2 initially failed when a sub-grid vessel width was represented by centre-point thresholding. Replacing this with true **cell area fractions** made `w_eff` mesh-independent and restored the expected Bi collapse. This is an implementation correction, not a model change, and matches the frozen definition `c_V in [0,1]` as vessel area fraction.

## Still open before Pilot A

V0 literature/biometry constants; spherical P1-FEM portions of V1–V4; formal 1024^2/20,000-step V6 phenotype reproduction; V7–V10. The next coding target is V6 instrumentation/phenotype scoring plus the spherical P1-FEM mesh utilities needed by V1/V2/V3/V4/V7/V8.
