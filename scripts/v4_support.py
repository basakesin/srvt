"""V4: support-front calibration on the 25 um blue-noise production mesh (continuous-time rule).

Sphere R0 = 8 mm, cap 110 degrees about the fovea, disc at 4.4 mm. r_A = v_A / (c l_e), l_e = mean
incident edge length of the vertex, c = C_RULE (srvt.constants.C_EDEN; 2.81 when the recorded results were made), inhibitor off. Occupation
times: site first-passage percolation (exact for constant rates). Front radius per 10-degree
sector about the disc = equivalent-area geodesic radius. Measured c = C_RULE * v_measured / v_A.
Variance of sector speed split into direction preference (common to mesh realisations), quenched
mesh disorder and Eden noise. Growth (physical length x1.5 over the run) uses the stepping
integrator SupportFront at dt = 0.21 h.
Usage: python scripts/v4_support.py [h_mm] [out_dir]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt import mesh as ME, support as SU, provenance  # noqa: E402

R0, TH = 8.0, np.deg2rad(110.0)
from srvt import constants as K  # noqa: E402
VA, DT, C_RULE = K.V_A_MM_PER_DAY, 0.21 / 24.0, K.C_EDEN    # results in results/v4 were made with 2.81
D_DF, R_INIT, NS = 4.4, 0.876, 36
H = float(sys.argv[1]) if len(sys.argv) > 1 else 0.025
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else 'results/v4'); OUT.mkdir(parents=True, exist_ok=True)
MESH_SEEDS, EDEN_SEEDS = [0, 1], [0, 1, 2]
T_END = 7.0 / VA
TIMES = np.linspace(0, T_END, 141)
FIT = (1.5, 6.0)


def geometry(S):
    D = np.array([R0 * np.sin(D_DF / R0), 0.0, R0 * np.cos(D_DF / R0)])
    e_r = np.array([np.cos(D_DF / R0), 0.0, -np.sin(D_DF / R0)]); e_t = np.array([0.0, 1.0, 0.0])
    dist0 = R0 * np.arccos(np.clip(S.X @ D / R0 ** 2, -1, 1))
    az = np.arctan2(S.X @ e_t, S.X @ e_r)
    sec = ((az + np.pi) / (2 * np.pi) * NS).astype(int) % NS
    return dist0, sec


def sector_radii(S, sec, occ):
    Ak = np.bincount(sec[occ], weights=S.m[occ], minlength=NS)
    return R0 * np.arccos(np.clip(1 - Ak / (2 * np.pi / NS * R0 ** 2), -1, 1))


def radii_from_T(S, sec, T, times):
    return np.array([sector_radii(S, sec, T <= t) for t in times])


def slopes(t, r, lo, hi):
    out = np.empty(NS)
    for k in range(NS):
        sel = (r[:, k] >= lo) & (r[:, k] <= hi)
        out[k] = np.polyfit(t[sel], r[sel, k], 1)[0]
    return out


def harmonics(m):
    F = np.fft.rfft(m - m.mean()) / len(m)
    return (2 * np.abs(F[1:7]) / m.mean()).tolist()


t0 = time.time()
res = dict(h_mm=H, c_rule=C_RULE, v_A=VA, R0=R0, cap_deg=110, d_DF=D_DF)
V = np.zeros((len(MESH_SEEDS), len(EDEN_SEEDS), NS)); Ve = np.zeros_like(V); Vl = np.zeros_like(V)
for a, ms in enumerate(MESH_SEEDS):
    S = ME.cap_blue(R0, TH, H, seed=ms)
    dist0, sec = geometry(S)
    seeds = dist0 <= R_INIT
    rate = VA / (C_RULE * S.vertex_edge_len)
    res['mesh%d' % ms] = dict(mesh_id=S.mesh_id, n=int(S.n), edge_mean=float(S.edge_len.mean()),
                             edge_cv=float(S.edge_len.std() / S.edge_len.mean()),
                             positive_offdiag_K=int(S.n_positive_offdiag), seconds_built=time.time() - t0)
    print('mesh %d: n=%d edge %.5f cv %.3f posK %d (%.0fs)' % (ms, S.n, S.edge_len.mean(), res['mesh%d' % ms]['edge_cv'],
                                                         S.n_positive_offdiag, time.time() - t0), flush=True)
    for b, es in enumerate(EDEN_SEEDS):
        E = np.random.default_rng(1000 * ms + es).exponential(size=S.n)
        T = SU.fpp_static(S, seeds, rate, E)
        r = radii_from_T(S, sec, T, TIMES)
        V[a, b] = slopes(TIMES, r, *FIT); Ve[a, b] = slopes(TIMES, r, 1.5, 3.5); Vl[a, b] = slopes(TIMES, r, 4.0, 6.0)
        print('  eden seed %d: median sector speed %.4f mm/day -> c = %.4f (%.0fs)' % (
            es, np.median(V[a, b]), C_RULE * np.median(V[a, b]) / VA, time.time() - t0), flush=True)
    if a == 0:
        # stepping integrator: static (must equal Dijkstra) and growth
        E = np.random.default_rng(7).exponential(size=S.n)
        Tst = SU.fpp_static(S, seeds, rate, E)
        nsteps = int(np.ceil(T_END / DT))

        def stepping(growth):
            fr = SU.SupportFront(S, seeds, None, E=E)
            rec_t, rec_r, rec_s = [], [], []
            for k in range(nsteps):
                t = k * DT
                s = 1.0 if growth is None else growth(t + 0.5 * DT)
                fr.step(t, DT, lambda idx: rate[idx] / s)
                if (k + 1) % 20 == 0:
                    rec_t.append(t + DT); rec_s.append(growth(t + DT) if growth else 1.0)
                    rec_r.append(sector_radii(S, sec, fr.occupied))
            return fr, np.array(rec_t), np.array(rec_r), np.array(rec_s)
        fr0, _, _, _ = stepping(None)
        t_last = nsteps * DT
        fin = np.isfinite(fr0.T)
        res['stepping_vs_dijkstra_max_abs_dT_days'] = float(np.max(np.abs(Tst[fin] - fr0.T[fin])))
        res['stepping_vs_dijkstra_occupied_mismatch'] = int(np.sum((Tst < t_last) != fin))
        print('  stepping vs Dijkstra: max |dT| = %.2e d, occupancy mismatch %d (%.0fs)' % (
            res['stepping_vs_dijkstra_max_abs_dT_days'], res['stepping_vs_dijkstra_occupied_mismatch'], time.time() - t0), flush=True)
        g = lambda tt: 1.0 + 0.5 * tt / T_END
        _, tg, rg, sg = stepping(g)
        # front speed relative to the tissue, in physical length: s(t) * d(material radius)/dt
        # (the stretch of tissue already covered, s' r, is not front advance)
        vg = np.empty(NS); vs = np.empty(NS)
        for k in range(NS):
            sel = (rg[:, k] >= FIT[0]) & (rg[:, k] <= FIT[1])
            vg[k] = np.mean(np.gradient(rg[sel, k], tg[sel]) * sg[sel])
        r_st = radii_from_T(S, sec, Tst, TIMES); vs = slopes(TIMES, r_st, *FIT)
        res['growth_physical_speed_ratio'] = float(np.median(vg) / np.median(vs))
        res['growth_sector_cv'] = float(vg.std() / vg.mean())
        print('  growth: physical/static speed %.4f, sector CV %.4f (%.0fs)' % (
            res['growth_physical_speed_ratio'], res['growth_sector_cv'], time.time() - t0), flush=True)
    del S
mean_all = V.mean()
sig_e2 = V.var(axis=1, ddof=1).mean()
M = V.mean(axis=1)
sig_q2 = max(0.0, M.var(axis=0, ddof=1).mean() - sig_e2 / len(EDEN_SEEDS))
G = M.mean(axis=0)
sig_s2 = max(0.0, G.var(ddof=1) - sig_q2 / len(MESH_SEEDS) - sig_e2 / V.shape[0] / V.shape[1])
c_runs = C_RULE * np.median(V, axis=2) / VA
res['random'] = dict(c_mesh=float(C_RULE * np.median(V) / VA), c_runs=c_runs.tolist(),
                     c_run_sd=float(c_runs.std(ddof=1)), speed_median=float(np.median(V)),
                     cv_direction=float(np.sqrt(sig_s2) / mean_all), cv_quenched=float(np.sqrt(sig_q2) / mean_all),
                     cv_eden_single_run=float(np.sqrt(sig_e2) / mean_all),
                     cv_total_single_run=float(V.std(axis=2).mean() / mean_all),
                     harmonic_amp_rel_grand_mean=harmonics(G),
                     early_late_ratio=float(np.median(Ve) / np.median(Vl)))
res['criteria'] = dict(sector_cv_lt_5pct=res['random']['cv_total_single_run'] < 0.05,
                       eccentricity_within_5pct=abs(res['random']['early_late_ratio'] - 1) < 0.05,
                       growth_within_5pct=abs(res.get('growth_physical_speed_ratio', np.nan) - 1) < 0.05)
res['provenance'] = provenance.record('V4', bio_seed='eden seeds 1000*mesh+seed', mesh_id=[res['mesh0']['mesh_id'], res['mesh1']['mesh_id']])
res['seconds'] = time.time() - t0
print('random:', json.dumps(res['random']), '\ncriteria:', res['criteria'], flush=True)
(OUT / ('V4_support_h%g.json' % H)).write_text(json.dumps(res, indent=1))
print('done (%.0fs)' % (time.time() - t0))
