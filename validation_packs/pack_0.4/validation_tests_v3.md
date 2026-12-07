# SRVT v3.0.1 — Verification protocol V0–V10

**Source of truth:** `SPEC_LOCKED.md`, especially Sections 10–12. This document converts the frozen criteria into an execution checklist. It does not change any criterion.

## Execution rule

No simulation bank may start until V0–V10 have a recorded PASS. V11 is optional. Every run writes specification version, code commit/hash, platform, seed, resolution and numerical tolerances.

| ID | What is being falsified | Minimal implementation | Frozen pass criterion | First artifact |
|---|---|---|---|---|
| V0 | Growth/device constants are under-specified or internally inconsistent | Literature table + derived growth geometry | Each fixed quantity cited; `L_ora(t)` and `Theta_ora(t)` derived; derived disc–fovea distance agrees with source values | `results/V0_constants.csv` |
| V1 | Exchange PDE does not reproduce its stated identities/limits or is boundary-sensitive | Planar FD pre-check, then spherical P1-FEM | `phi=1-w` <1e-10; Pi=1e-3 and 1e4 limits <1% absolute error; Neumann vs `phi=1` ora `|SMD|<0.1` | `results/V1_field_limits.json` |
| V2 | Bi is not a representation-stable exchange coordinate | 2 meshes × 2 vessel representations × deltaV sweep | `Bi_c` within ±15%; normalised front response collapses on Bi | `results/V2_bi_invariance.csv` |
| V3 | `g_ref(Pi,deltaV)` or `v0` normalisation is ill-defined | Canonical flat front, probe `0.2 ell_D`, >=20×8 table | Full prior coverage; `v0` reproduces Yoshimura beta exactly at Pi=0, eta=1 | `results/V3_gref_table.csv` |
| V4 | Eden support dynamics are mesh/eccentricity/direction dependent | Production mesh front propagation with inhibitor off/on | speed uniform within 5%; angular speed CV <5%; measure `c` | `results/V4_support_calibration.csv` |
| V5 | Random motion or spherical step implementation introduces drift/geometric error | 1e4 field-free tips; kappa=0; exact sphere Exp comparison | mean displacement within 3 SE of zero; kappa=0 matches iid uniform; projected step <1e-3 mm from Exp | `results/V5_random_geometry.json` |
| V6 | Independent MY-fixed implementation fails to reproduce Yoshimura mechanism | Planar published setup and constants | Six phenotypes reproduced; orientation/verticality within reported 10-realisation spread; psi-range sensitivity run | `results/V6_my_fixed/` |
| V7 | Spherical port changes the local mechanism | Growth off; sphere vs planar within 3 mm of fovea | `|SMD|<0.2` for >=90% of statistics | `results/V7_spherical_port.csv` |
| V8 | FEM/probe/update approximation changes model behaviour or lower `ell_D` is unresolved | Kernel vs FEM, tip vs probe, k sweep, production/validation mesh | `|SMD|<0.2`; choose largest k with <0.1 SD change vs k=1; mesh lower-bound passes | `results/V8_solver.csv` |
| V9 | Pi leaks into value-based branching/migration rules despite orthogonalisation | Fixed geometry, Pi sweep | xi and branch probability identical across Pi to numerical tolerance | `results/V9_value_rules.json` |
| V10 | Simulation is not reproducible across OS/platform | Frozen seeds on Windows and Linux | same statistics to 1e-6 relative, or `|SMD|<0.05` | `results/V10_repro.csv` |
| V11 | GPU path adds complexity without sufficient gain | End-to-end benchmark | adopt GPU only if >=3× faster | `results/V11_benchmark.csv` |

## Order of work

### Block A — numerical core
V1 → V2 → V3 → V5. V4 can run in parallel after the mesh representation exists.

### Block B — biological comparator
V6 only after the Block A utilities are stable. Do not introduce Bi>0, free eta, growth, RetCam, or remodelling into the V6 reproduction.

### Block C — spherical/general model
V7 → V8 → V9 → V10.

### Bank gate
Pilot A starts only after all V0–V10 rows have a PASS record. Gate A/B remain exactly as frozen in Section 10 of the specification.

## Current pack status

- **V0:** not started; now the critical dependency for production geometry.
- **V1:** planar pass and synthetic spherical P1-FEM arm passes frozen numerical thresholds; formal production-geometry run pending V0.
- **V2:** planar Bi pre-check passed. Corrected spherical design will keep physical `w_eff` fixed and vary `ell_D`; production/validation mesh test pending V0.
- **V3:** 21x8 planar table complete; production table waits for V8 equivalence.
- **V4:** mesh instrumentation implemented. Hex mesh rejected for directional bias; sunflower candidate reaches sector-speed CV <5% at ~0.05 mm mean edge in a static production-like pre-check. Formal growing-mesh run pending V0.
- **V5:** PASS.
- **V6:** clean-room implementation and phenotype instrumentation complete; formal canonical 1024^2/20,000-step multi-seed reproduction pending external compute.
- **V7:** pending V6.
- **V8:** pending V6/V7.
- **V9:** PASS.
- **V10:** local deterministic arm PASS; Windows/Linux comparison pending.
- **V11:** optional, not started.
