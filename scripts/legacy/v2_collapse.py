"""V2 second clause: the normalised stability response R collapses on Bi across delta_V.
Planar canonical front (spacing 0.5 l_D, middle tip protruding 0.25 l_D, probe 0.2 l_D), regular mesh
h = 0.025 l_D, compact deposition with the physical ratio r_s / w_V fixed (r_s 0.066 mm, w_V 0.0438 mm),
l_D = 2.0, 1.0, 0.5, 0.33 mm. R is interpolated to a common Bi grid; reports the spread across delta_V."""
import sys, time
import numpy as np
from common import rect_mesh, FieldSolver, front_lines, probe_grad, save
from srvt3.raster import raster_compact
RS = float(sys.argv[1]) if len(sys.argv) > 1 else 0.066
WV = 0.0438
M = rect_mesh(8.0, 8.0, 0.025)
lines, tips = front_lines(8.0, 0.5, 4.0, 0.25)
BI = np.logspace(-2, 2, 17)
res = {'Bi': BI.tolist(), 'r_s_mm': RS}; t0 = time.time()
curves = []
for ld in (2.0, 1.0, 0.5, 0.33):
    dv = WV / ld
    c = raster_compact(M, lines, dv, RS / ld)
    fs = FieldSolver(M, 1.0, rtol=1e-9)
    Rr = []
    for bi in BI:
        gm, gf = probe_grad(M, fs.phi(c, 2 * bi / dv), tips, 0.2)
        Rr.append(gm / gf)
    curves.append(Rr)
    res['l_D=%g' % ld] = dict(delta_V=dv, R=Rr)
    print('l_D=%.2f delta_V=%.4f: R(Bi=0.01)=%.4f R(1)=%.4f R(100)=%.4f (%.0fs)' % (ld, dv, Rr[0], Rr[8], Rr[-1], time.time() - t0), flush=True)
C = np.array(curves)
res['max_spread'] = float((C.max(0) - C.min(0)).max())
res['spread_by_Bi'] = (C.max(0) - C.min(0)).tolist()
print('max spread of R across delta_V at matched Bi: %.4f' % res['max_spread'])
save('V2_collapse_rs%g' % RS, res)
