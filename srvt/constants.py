"""Numerical constants in force (spec version in srvt.SPEC_VERSION).

C_EDEN: lattice factor of the continuous-time support rule on the production mesh generator
(srvt.mesh.cap_blue, 25 um). v3.0.2 recorded 2.81 (earlier generator, 35 um); V4 on the production
mesh gave 2.98 +- 0.035, adopted in v3.0.3 (approved 2026-11-30)."""
C_EDEN_V302 = 2.81
C_EDEN_V303 = 2.98
C_EDEN = C_EDEN_V303
V_A_MM_PER_DAY = 0.32
