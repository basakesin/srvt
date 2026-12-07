"""V3 supplement: full-table interpolation error measured directly at points that lie between table
nodes in BOTH Pi and delta_V (geometric midpoints of l_D and of Pi), on the reference mesh."""
import json, sys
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
ld_mid = np.sqrt(LD[:-1] * LD[1:]); pi_mid = 10 ** (0.5 * (np.log10(P[1:-1]) + np.log10(P[2:])))
rows = []
for ld in ld_mid:
    dv = D.W_V_MM / ld
    c = D.deposit(M, lines, dv, D.R_S_MM / ld)
    for Pi in pi_mid[::2]:
        g, _ = C.g_canonical(M, fs, c, Pi, probes)
        gi = float(np.exp(f([[np.log10(Pi), np.log(dv)]])[0]))
        rows.append(dict(l_D=float(ld), Pi=float(Pi), Bi=float(Pi * dv / 2), rel_err=gi / g - 1))
    print('l_D %.3f done' % ld, flush=True)
e = np.array([[r['Bi'], r['rel_err']] for r in rows]); ins = (e[:, 0] >= 0.01) & (e[:, 0] <= 100)
out = dict(points=rows, n=len(rows), max_abs_err_inside_Bi_prior=float(np.abs(e[ins, 1]).max()),
           max_abs_err_all=float(np.abs(e[:, 1]).max()), median_abs_err=float(np.median(np.abs(e[:, 1]))))
Path('results/v3/V3_midpoints_2d.json').write_text(json.dumps(out, indent=1))
print('2-D midpoints: n=%d, max |err| inside Bi prior %.5f, all %.5f, median %.5f' % (
    len(rows), out['max_abs_err_inside_Bi_prior'], out['max_abs_err_all'], out['median_abs_err']))
