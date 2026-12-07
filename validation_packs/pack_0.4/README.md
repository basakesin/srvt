# SRVT v3 validation pack 0.4

Verification-first implementation package for **SRVT v3.0.1 — Frozen Theoretical Specification**.
`SPEC_LOCKED.md` is unchanged and remains the source of truth.

This package is **not Phase 0B**. It contains verification, clean-room comparator work, and the V0 literature/biometry lock draft.

## Current formal status

- Automated tests: **15/15 pass**.
- V5: PASS.
- V9: PASS.
- V10 local deterministic arm: PASS; Windows/Linux comparison pending.
- V1 synthetic spherical/planar arms meet their numeric checks; formal production-geometry closure waits for V0.
- V2 planar nondimensional pre-check: pass; formal production spherical test waits for V0.
- V4 quasi-isotropic mesh candidate meets the directional-bias pre-check; formal growing-mesh calibration waits for V0.
- V6 MY-fixed clean-room implementation and phenotype instrumentation exist; formal 1024² / 20,000-step validation remains pending.
- V0: **PARTIAL, not PASS**. See `V0_LITERATURE_LOCK_DRAFT.md` and `STATUS_0.4.md`.

## V0 additions

Published data now support a canonical in-vivo disc–fovea distance, external axial-length growth references, a relative human peripheral-retinal growth trajectory, and provisional PanoCam Pro device metadata. The unresolved items are deliberately explicit: `R(t)`, `r_c`, sigma transition width, the resulting growth-map tables, and local device export/lens confirmation.

## Quick start

```bash
python -m pip install -r requirements.txt
python -m pytest -q
PYTHONPATH=. python scripts/run_surface_v1.py
PYTHONPATH=. python scripts/run_v9_value_invariance.py
PYTHONPATH=. python scripts/run_v10_local_repro.py
```

## Next execution order

1. Close the remaining V0 geometry derivation transparently.
2. Re-run V1/V2/V4 on the production geometry.
3. Run canonical MY-fixed V6 on the user's laptop/server.
4. V7 then V8.
5. Finish V10 Windows/Linux.
6. Pilot A only after V0–V10 have formal PASS records.
