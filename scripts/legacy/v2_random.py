"""V2 on the isotropic random mesh: Bi crossover of a protruding tip (sphere, R 8 mm, l_D 0.438 mm,
probe 0.2 l_D), compact deposition r_s 0.065 / 0.075 mm, production h 0.035 mm (two mesh realisations)
versus validation h 0.025 mm. Reports Bi_c and the full R(Pi) curves."""
import time, numpy as np
from common import FieldSolver, crossing, save
from srvt3.mesh import cap_mesh_random
from srvt3.raster import raster_compact
R, TH, LD, WV = 8.0, np.deg2rad(60.0), 0.438, 0.0438
SF, SP, PROT, DP = 5.0, 0.5 * LD, 0.25 * LD, 0.2 * LD
PIS = np.logspace(0, 4, 17)
def pt(s, ph):
    return np.c_[R * np.sin(s / R) * np.cos(ph), R * np.sin(s / R) * np.sin(ph), R * np.cos(s / R)]
dphi = SP / (R * np.sin(SF / R)); phis = np.arange(-np.pi / 3, np.pi / 3 + 1e-9, dphi); mid = len(phis) // 2
lines, probes = [], []
for k, ph in enumerate(phis):
    sf = SF + (PROT if k == mid else 0.0); lines.append(pt(np.linspace(1.5, sf, 300), ph)); probes.append(pt(np.array([sf + DP]), ph)[0])
probes = np.array(probes); Ltot = sum(np.linalg.norm(np.diff(l, axis=0), axis=1).sum() for l in lines)
k = np.arange(len(phis)); keep = (k >= 3) & (k < len(phis) - 3) & (k != mid)
res = {'Pi': PIS.tolist()}; t0 = time.time()
for h, seed in [(0.035, 0), (0.035, 1), (0.025, 0)]:
    S = cap_mesh_random(R, TH, h, seed=seed)
    fs = FieldSolver(S, LD, rtol=1e-9)
    for rs in (0.065, 0.075):
        c = raster_compact(S, lines, WV, rs); dv = float((c * S.m).sum() / Ltot) / LD
        Rr = np.array([np.linalg.norm(S.interp_vec(S.vertex_grad(fs.phi(c, Pi)), probes), axis=1) for Pi in PIS])
        Rr = Rr[:, mid] / np.median(Rr[:, keep], axis=1)
        Bic = crossing(PIS, Rr) * dv / 2
        res['h=%g,seed=%d,rs=%g' % (h, seed, rs)] = dict(n=int(S.n), edge_mean=float(S.edge_len.mean()), delta_V=dv, Bi_c=Bic, R=Rr.tolist())
        print('h=%.3f seed %d (n=%d, edge %.4f) r_s=%.3f: delta_V=%.4f Bi_c=%.2f R(1)=%.4f R(1e4)=%.4f (%.0fs)' % (
            h, seed, S.n, S.edge_len.mean(), rs, dv, Bic, Rr[0], Rr[-1], time.time() - t0), flush=True)
save('V2_random', res)
