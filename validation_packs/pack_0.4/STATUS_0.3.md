# SRVT v3 validation pack 0.3 — status

**Frozen specification:** unchanged from pack 0.2. SHA-256:
`6c41e04db3a77abe9911fc6ffe4d9f890f89f0fa41da0a70da6fe2098bb4d3ad`.

## Results in this pack

| Item | Result | Decision |
|---|---|---|
| Automated tests | 12/12 pass | Core verification code internally consistent. |
| V1 surface P1-FEM | Synthetic spherical arm passes | At edge targets 0.24/0.12 mm, `phi=1-w` max error 1.2e-14/1.7e-14; additive-limit error 1.41e-4/1.33e-4; absorber tissue error 4.75e-4/1.16e-3; Neumann-vs-outer-Dirichlet interior-gradient SMD 0.00195/0.00168. Formal V1 still waits for V0 production geometry. |
| V4 mesh choice | Important implementation finding | Hexagonal material lattice retained 6-fold direction bias. Deterministic sunflower/Delaunay mesh reduced it with refinement. At mean edge 0.0506 mm (23,721 vertices, 32 seeds), ensemble sector-speed CV = **0.0441**, below the frozen 5% directional-bias threshold, with provisional static-mesh `c = 2.358`. Use sunflower-style quasi-isotropic meshing for the production candidate; repeat after V0 growth geometry. |
| V5 | PASS | Unchanged from pack 0.2. |
| MY-fixed branch state | Corrected implementation bug | Previous array of prior tip positions became misaligned after a branching event. Each tip now explicitly carries its frozen last-movement heading. This is an implementation correction to Section 5, not a model amendment. |
| MY-fixed coarse resolution | **Not valid phenotype evidence** | A 512-grid run cannot be interpreted by simply changing pixel size. Preserving the discrete screened-kernel integral requires source-area compensation (`u0` scales with pixel area), and coarse tip/branch dynamics still change. Formal V6 therefore remains canonical 1024^2 only. |
| V6 instrumentation | Implemented, not passed | Yoshimura-style FFT axial orientation, eight FAZ-adjacent ROIs, FAZ occupancy, temporal avascular-corridor screen and notch screen are coded. Published paper confirms FFT global orientation and ROI verticality framework; formal comparison needs canonical runs and reference-spread locking. |
| V9 | **PASS** | Across Pi = 0 to 10^4 at fixed geometry, max absolute difference in migration inhibition and branch probability = exactly 0. |
| V10 local arm | PASS | Same seed reproduces cells, support and tips bit-for-bit; SHA-256 hashes recorded. Formal V10 still requires Windows/Linux comparison. |

## V2 spherical-design correction

An exploratory surface sweep initially varied the *physical* vessel-field support width to change `delta_V`. That is not the frozen model: `w_V = 0.0438 mm` is fixed and `delta_V = w_eff / ell_D` changes primarily through `ell_D`. Those exploratory files were moved to `results/debug_v2_surface/` and are excluded from gate decisions. The corrected production test will keep `w_eff` fixed and vary `ell_D` after V0 geometry is closed.

## Compute observation for formal V6

Canonical 1024^2 MY-fixed is substantially heavier than the 512 smoke path in this workspace. A 1024^2, 1000-step run took about 17 s and 1500 steps about 26 s, but longer interactive runs are unsuitable for the session limits. The formal 20,000-step multi-seed V6 should therefore be run with the packaged code on the user's laptop/server rather than treated as an interactive workspace job.

## What is still required before Pilot A

V0; production-geometry closure of V1/V2/V4; formal V3 after V8; formal V6; V7; V8; cross-platform V10. V9 and V5 are closed.
