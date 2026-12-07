"""V3 add-on: canonical-front probe gradient on the production discretisation (random mesh, mean edge
35 um) against the g_ref table (regular mesh, h = 0.025 l_D), compact deposition r_s 0.075 mm.
Planar, normalised units (l_D = 1): h = 0.035 / l_D, delta_V = 0.0438 / l_D, r_s = 0.075 / l_D."""
import json, time, numpy as np
from scipy.interpolate import RegularGridInterpolator
from common import FieldSolver, front_lines, probe_grad, save, OUT
from srvt3.mesh import rect_mesh_random
from srvt3.raster import raster_compact
tab = json.load(open(OUT + '/V3_gref_compact_rs0.075.json'))
G = np.array(tab['g_ref']); P0 = np.array(tab['Pi']); DV = np.array(tab['delta_V'])
interp = RegularGridInterpolator((np.log10(P0[1:]), np.log(DV)), np.log(G[1:]), method='cubic')
g0_over_dv = np.mean(G[0] / DV)
PIS = [0.0, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4]
lines, tips = front_lines(8.0, 0.5, 4.0, 0.0)
res = {}; t0 = time.time()
for ld in (0.33, 0.40, 0.438, 0.7, 1.0, 2.0):
    dv, rs, hn = 0.0438 / ld, 0.075 / ld, 0.035 / ld
    rows = []
    for seed in (0, 1):
        M = rect_mesh_random(8.0, 8.0, hn, seed=seed)
        c = raster_compact(M, lines, dv, rs); fs = FieldSolver(M, 1.0, rtol=1e-9)
        g = []
        for Pi in PIS:
            phi = 1.0 - fs.w0(c) if Pi == 0 else fs.phi(c, Pi)
            g.append(probe_grad(M, phi, tips, 0.2)[1])
        rows.append(g)
    g = np.array(rows).mean(0)
    ref = np.array([g0_over_dv * dv if Pi == 0 else np.exp(interp([[np.log10(Pi), np.log(dv)]])[0]) for Pi in PIS])
    ratio = g / ref
    res['l_D=%g' % ld] = dict(h_over_lD=hn, n=int(M.n), ratio_prod_to_table=ratio.tolist(), seed_spread=(np.abs(np.diff(np.array(rows), axis=0))[0] / ref).tolist())
    print('l_D=%.3f (h/l_D %.3f, n %d): production/table =' % (ld, hn, M.n), np.round(ratio, 3), ' seed diff', np.round(res['l_D=%g' % ld]['seed_spread'], 3), '(%.0fs)' % (time.time() - t0), flush=True)
res['Pi'] = PIS
save('V3_prodmesh', res)
