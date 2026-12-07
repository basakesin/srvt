# Discarded spherical V2 exploratory sweeps

These files are **not gate evidence**. The first spherical crossover experiment changed
`w_eff` at fixed `ell_D` to vary `delta_V`. That is not the physical v3.0.1 model,
because the frozen field-interaction support width is fixed in millimetres and
`delta_V = w_eff / ell_D` changes primarily through `ell_D`. The experiment was useful
for exposing this distinction but is excluded from V2 decisions.

The corrected spherical V2 refinement will keep `w_eff = 0.0438 mm` fixed, vary
`ell_D`, and use production/validation surface meshes after V0 geometry is closed.
Planar V2 evidence from pack 0.2 remains valid as a nondimensional pre-check.
