from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from srvt_v3.field_planar import solve_phi, solve_w, solve_w0, solve_dirichlet_absorber
from srvt_v3.circular import sample_von_mises_increment, unit_vectors
from srvt_v3.geometry import sphere_exp, tangent_step_then_project


def main():
    out = ROOT / "results" / "smoke_v0.1.json"
    n = 61
    h = 0.04
    ell = 0.5
    c = np.zeros((n, n))
    c[:, n//2-1:n//2+2] = 1.0

    identity = {}
    for pi in (0.01, 30.0, 3000.0):
        phi = solve_phi(c, ell, pi, h)
        w = solve_w(c, ell, pi, h)
        identity[str(pi)] = float(np.max(np.abs(phi - (1.0 - w))))

    w_add = solve_w(c, ell, 1e-3, h)
    w0 = solve_w0(c, ell, h)
    additive_err = float(np.max(np.abs(w_add - w0)))

    phi_abs = solve_phi(c, ell, 1e4, h)
    phi_dir = solve_dirichlet_absorber(c, ell, h)
    dirichlet_err = float(np.max(np.abs(phi_abs - phi_dir)))

    rng = np.random.default_rng(20261017)
    theta = sample_von_mises_increment(rng, 0.0, size=100_000)
    mean_vec = unit_vectors(theta).mean(axis=0)

    radius = 8.0
    x = np.array([0.0, 0.0, radius])
    geom_errors = {}
    for s in (0.05, 0.1, 0.2, 0.4):
        d = np.array([s, 0.0, 0.0])
        geom_errors[str(s)] = float(np.linalg.norm(sphere_exp(x,d,radius)-tangent_step_then_project(x,d,radius)))

    payload = {
        "spec_version": "SRVT v3.0.1 — Frozen Theoretical Specification",
        "pack_version": "0.1.0",
        "V1_identity_max_abs": identity,
        "V1_additive_proxy_max_abs": additive_err,
        "V1_dirichlet_proxy_max_abs": dirichlet_err,
        "V5_uniform_mean_vector": mean_vec.tolist(),
        "V5_projection_error_mm": geom_errors,
        "note": "Smoke checks only; these do not constitute formal PASS for V1/V5 until frozen geometries and full criteria are run."
    }
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload, indent=2))

if __name__ == "__main__":
    main()
