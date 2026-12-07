"""Production cost of one field update on the 110-degree cap (random mesh): AMG set-up, cold solve and
warm-started solve after a one-step network change, at production tolerance (rtol 1e-6)."""
import sys, time
import numpy as np
from common import FieldSolver, save
from srvt3.mesh import cap_mesh_random
from srvt3.raster import raster_compact

R, TH, LD, WV, RS = 8.0, np.deg2rad(110.0), 0.438, 0.0438, 0.066
D = np.array([R * np.sin(4.4 / R), 0.0, R * np.cos(4.4 / R)])
rng = np.random.default_rng(0)
res = {}
for h in [float(a) for a in sys.argv[1:]] or [0.05, 0.035]:
    t = time.time(); S = cap_mesh_random(R, TH, h, seed=0); t_mesh = time.time() - t
    # synthetic mid-stage network: 160 wiggly geodesic rays from the disc, lengths 2-4 mm
    e1 = np.array([np.cos(4.4 / R), 0.0, -np.sin(4.4 / R)]); e2 = np.array([0.0, 1.0, 0.0])
    lines = []
    for k in range(160):
        a = 2 * np.pi * k / 160 + 0.02 * rng.standard_normal()
        L = rng.uniform(2.0, 4.0); s = np.linspace(0.5, L, 120)
        ang = a + 0.05 * np.cumsum(rng.standard_normal(len(s))) / np.sqrt(len(s))
        dirs = np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2
        lines.append(np.cos(s / R)[:, None] * D + R * np.sin(s / R)[:, None] * dirs)
    c = raster_compact(S, lines, WV, RS)
    out = {}
    for rb in (1, 50):
        fs = FieldSolver(S, LD, rtol=1e-6, rebuild=rb)
        t = time.time(); fs.phi(c, 10.0); t_cold = time.time() - t           # includes AMG set-up
        # one model step: every tip advances 3 um
        lines2 = [np.vstack([l, l[-1] + 0.003 * (l[-1] - l[-2]) / np.linalg.norm(l[-1] - l[-2])]) for l in lines]
        c2 = raster_compact(S, lines2, WV, RS)
        t = time.time(); fs.phi(c2, 10.0); t_warm = time.time() - t
        out['rebuild=%d' % rb] = dict(first_solve_s=t_cold, warm_solve_s=t_warm)
    t = time.time(); c3 = raster_compact(S, lines2, WV, RS); t_raster = time.time() - t
    res['h=%g' % h] = dict(n=int(S.n), mesh_s=t_mesh, raster_s=t_raster, **out)
    print('h=%.3f n=%d: mesh %.0fs, raster %.2fs, %s' % (h, S.n, t_mesh, t_raster, out), flush=True)
save('bench_field', res)
