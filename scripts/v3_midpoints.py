"""V3 supplement: interpolation error of the full g_ref table, measured directly at Pi midpoints
(half-log steps) for three delta_V values on the reference mesh."""
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt import mesh as ME, deposition as D, canonical as C, field as F  # noqa: E402
z = np.load('results/v3/V3_table_cache.npz'); G, DV = z['G'], z['DV']
P = np.r_[0.0, np.logspace(-2, 5, 19)]; LD = np.geomspace(0.33, 2.0, 8)
o = np.argsort(DV)
f = RegularGridInterpolator((np.log10(P[1:]), np.log(DV[o])), np.log(G[1:][:, o]), method='cubic')
M = ME.rect_regular(C.W, C.H, 0.025); lines, probes = C.front_lines(); fs = F.FieldSolver(M, 1.0, rtol=1e-10)
mid = 10 ** (0.5 * (np.log10(P[1:-1]) + np.log10(P[2:])))
rows = []
for j in (0, 3, 7):
    c = D.deposit(M, lines, D.W_V_MM / LD[j], D.R_S_MM / LD[j])
    for Pi in mid:
        g, _ = C.g_canonical(M, fs, c, Pi, probes)
        gi = float(np.exp(f([[np.log10(Pi), np.log(DV[j])]])[0]))
        rows.append(dict(l_D=float(LD[j]), Pi=float(Pi), Bi=float(Pi * DV[j] / 2), rel_err=gi / g - 1))
e = np.array([[r['Bi'], r['rel_err']] for r in rows]); ins = (e[:, 0] >= 0.01) & (e[:, 0] <= 100)
out = dict(points=rows, max_abs_err_inside_Bi_prior=float(np.abs(e[ins, 1]).max()), max_abs_err_all=float(np.abs(e[:, 1]).max()))
Path('results/v3/V3_midpoints.json').write_text(json.dumps(out, indent=1))
print('full-table interpolation error at Pi midpoints: inside Bi prior %.5f, all %.5f' % (out['max_abs_err_inside_Bi_prior'], out['max_abs_err_all']))
