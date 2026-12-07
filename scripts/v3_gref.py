"""V3: g_ref(Pi, delta_V) table on the reference mesh and its check on the 25 um production mesh.

Reference: regular equilateral mesh, h = 0.025 l_D (normalised units), 20 Pi x 8 delta_V
(l_D 0.33-2.0 mm, w_V = 0.0438 mm, r_s = 0.066 mm). Checks: monotone in Pi, g_ref(0)/delta_V,
interpolation error at doubled spacing. Production: blue-noise meshes with mean edge 25 um, i.e.
h = 0.025 mm / l_D, two mesh realisations, ratio of the canonical-front gradient to the table.
Usage: python scripts/v3_gref.py [out_dir]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator, CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt import mesh as ME, deposition as D, canonical as C, field as F, provenance  # noqa: E402

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'results/v3'); OUT.mkdir(parents=True, exist_ok=True)
W_V, R_S, H_REF, H_PROD = D.W_V_MM, D.R_S_MM, 0.025, 0.025
LD_TAB = np.geomspace(0.33, 2.0, 8)
PI_TAB = np.r_[0.0, np.logspace(-2, 5, 19)]
t0 = time.time()

# ---------------------------------------------------------------- reference table
Mref = ME.rect_regular(C.W, C.H, H_REF)
lines, probes = C.front_lines()
fs = F.FieldSolver(Mref, 1.0, rtol=1e-10)
G = np.zeros((len(PI_TAB), len(LD_TAB))); DV = np.zeros(len(LD_TAB)); CLIP = np.zeros(len(LD_TAB))
cache = OUT / 'V3_table_cache.npz'
if cache.exists():
    z = np.load(cache); G, DV, CLIP = z['G'], z['DV'], z['CLIP']
for j, ld in enumerate(LD_TAB if not cache.exists() else []):
    c, CLIP[j] = D.deposit(Mref, lines, W_V / ld, R_S / ld, return_clip=True)
    DV[j] = W_V / ld
    x0 = None
    for i, Pi in enumerate(PI_TAB):
        G[i, j], phi = C.g_canonical(Mref, fs, c, Pi, probes, x0=x0)
        x0 = phi if Pi > 0 else None
    print('table l_D=%.3f delta_V=%.4f clip=%.4f g(0)/dV=%.4f g(1e5)=%.4f (%.0fs)' % (
        ld, DV[j], CLIP[j], G[0, j] / DV[j], G[-1, j], time.time() - t0), flush=True)
np.savez(cache, G=G, DV=DV, CLIP=CLIP)


def make_interp(P, Dv, Gt):
    o = np.argsort(Dv); Dv = np.asarray(Dv)[o]; Gt = np.asarray(Gt)[:, o]
    f = RegularGridInterpolator((np.log10(P[1:]), np.log(Dv)), np.log(Gt[1:]), method='cubic')
    g0 = CubicSpline(np.log(Dv), np.log(Gt[0]))
    def g(Pi, dv):
        return float(np.exp(g0(np.log(dv)))) if Pi == 0 else float(np.exp(f([[np.log10(Pi), np.log(dv)]])[0]))
    return g


gref = make_interp(PI_TAB, DV, G)
# interpolation error at doubled spacing: build from every other Pi and delta_V, test at the rest
ki = np.r_[0, np.arange(1, 20, 2)]; kj = np.arange(0, 8, 2)
g2 = make_interp(PI_TAB[ki], DV[kj], G[np.ix_(ki, kj)])
err = []
for i in range(1, 20):
    for j in range(1, 7):
        if i in ki and j in kj:
            continue
        if not (DV[kj].min() <= DV[j] <= DV[kj].max()):
            continue
        Bi = PI_TAB[i] * DV[j] / 2
        err.append((PI_TAB[i], DV[j], Bi, g2(PI_TAB[i], DV[j]) / G[i, j] - 1))
err = np.array(err)
inside = (err[:, 2] >= 0.01) & (err[:, 2] <= 100)
monotone = bool(np.all(np.diff(G[1:], axis=0) > 0))
table = dict(Pi=PI_TAB.tolist(), l_D_mm=LD_TAB.tolist(), delta_V=DV.tolist(), g_ref=G.tolist(), clip_share=CLIP.tolist(),
             g0_over_deltaV=(G[0] / DV).tolist(), monotone_in_Pi=monotone,
             interp_err_doubled_max_inside_Bi_prior=float(np.abs(err[inside, 3]).max()),
             interp_err_doubled_max_all=float(np.abs(err[:, 3]).max()),
             reference_mesh=dict(kind='regular', h_over_lD=H_REF, n=int(Mref.n), mesh_id=Mref.mesh_id),
             r_s_mm=R_S, w_V_mm=W_V)
print('monotone', monotone, 'g0/dV', np.round(G[0] / DV, 4), 'interp err (doubled spacing) inside Bi prior %.4f, all %.4f' % (
    table['interp_err_doubled_max_inside_Bi_prior'], table['interp_err_doubled_max_all']), flush=True)

# ---------------------------------------------------------------- production check, 25 um
PIS = [0.0, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4]
prod = {}
for ld in (0.35, 0.40, 0.438, 0.7, 1.0, 2.0):
    hn, dv, rs = H_PROD / ld, W_V / ld, R_S / ld
    rows, ids = [], []
    for seed in (0, 1):
        M = ME.rect_blue(C.W, C.H, hn, seed=seed)
        c = D.deposit(M, lines, dv, rs); fsp = F.FieldSolver(M, 1.0, rtol=1e-10)
        rows.append([C.g_canonical(M, fsp, c, Pi, probes)[0] for Pi in PIS]); ids.append(M.mesh_id)
    g = np.array(rows)
    ref = np.array([gref(Pi, dv) for Pi in PIS])
    ratio = g.mean(0) / ref
    bi = np.array(PIS) * dv / 2
    in_prior = (bi >= 0.01) & (bi <= 100) | (np.array(PIS) == 0)
    prod['l_D=%g' % ld] = dict(h_over_lD=hn, mesh_ids=ids, n=int(M.n), edge_mean_mm=float(M.edge_len.mean() * ld),
                              ratio=ratio.tolist(), seed_diff=(np.abs(g[0] - g[1]) / ref).tolist(),
                              Bi=bi.tolist(), in_Bi_prior=in_prior.tolist(),
                              max_abs_dev_in_prior=float(np.abs(ratio[in_prior] - 1).max()),
                              positive_offdiag_K=int(M.n_positive_offdiag))
    print('l_D=%.3f h/l_D=%.4f n=%d edge=%.4f mm: prod/table' % (ld, hn, M.n, M.edge_len.mean() * ld), np.round(ratio, 4),
          'max|dev| in prior %.4f' % prod['l_D=%g' % ld]['max_abs_dev_in_prior'], '(%.0fs)' % (time.time() - t0), flush=True)
res = dict(table=table, production_25um=dict(Pi=PIS, by_l_D=prod),
           provenance=provenance.record('V3', bio_seed=None, mesh_id='see entries'), seconds=time.time() - t0)
(OUT / 'V3_gref_25um.json').write_text(json.dumps(res, indent=1))
print('done %.0fs' % (time.time() - t0))
