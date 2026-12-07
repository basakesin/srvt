"""V4 (isotropic mesh) — support-front rule P = 1 - exp(-r_A dt), r_A = v_A/(c l_e), inhibitor off, on
blue-noise random cap meshes versus the ring mesh. Front radius per 10-degree sector around the disc =
equivalent-area geodesic radius. Variance of sector speed split into direction preference (common to
mesh realisations), quenched mesh disorder (differs between realisations) and Eden noise (between seeds).
Usage: python v4_random.py [h_mm]"""
import sys, time
import numpy as np
from common import cap_mesh, save
from srvt3.mesh import cap_mesh_random

R0, TH = 8.0, np.deg2rad(110.0)
VA, DT, C_RULE = 0.32, 0.21 / 24.0, 2.65
D_DF, R_INIT, NS = 4.4, 0.876, 36
H = float(sys.argv[1]) if len(sys.argv) > 1 else 0.035
MESH_SEEDS, EDEN_SEEDS = [0, 1], [0, 1, 2]
N_STEPS = int(7.0 / VA / DT)
T_END = N_STEPS * DT


def geometry(S):
    D = np.array([R0 * np.sin(D_DF / R0), 0.0, R0 * np.cos(D_DF / R0)])
    e_r = np.array([np.cos(D_DF / R0), 0.0, -np.sin(D_DF / R0)]); e_t = np.array([0.0, 1.0, 0.0])
    dist0 = R0 * np.arccos(np.clip(S.X @ D / R0 ** 2, -1, 1))
    az = np.arctan2(S.X @ e_t, S.X @ e_r)
    sec = ((az + np.pi) / (2 * np.pi) * NS).astype(int) % NS
    return dist0, sec


def run(S, geo, seed, growth=None, rec_every=25):
    dist0, sec = geo
    rng = np.random.default_rng(seed)
    occ = dist0 <= R_INIT
    A = S.adj.astype(np.float32); le0 = S.vertex_edge_len
    dphi = 2 * np.pi / NS
    rec = []
    for t in range(N_STEPS + 1):
        s = 1.0 if growth is None else growth(t * DT)
        if t % rec_every == 0:
            Ak = np.bincount(sec[occ], weights=S.m[occ], minlength=NS)          # material area per sector
            rk = R0 * np.arccos(np.clip(1 - Ak / (dphi * R0 ** 2), -1, 1))
            rec.append((t * DT, s, rk))
        cand = ((A @ occ.astype(np.float32)) > 0) & ~occ
        P = 1.0 - np.exp(-VA / (C_RULE * le0 * s) * DT)                         # physical edge length
        occ = occ | (cand & (rng.random(S.n) < P))
    return rec


def slopes(rec, lo, hi, physical=False):
    t = np.array([a for a, _, _ in rec]); s = np.array([b for _, b, _ in rec]); r = np.array([c for _, _, c in rec])
    out = np.empty(NS)
    for k in range(NS):
        sel = (r[:, k] >= lo) & (r[:, k] <= hi)
        out[k] = np.mean(np.gradient(r[sel, k], t[sel]) * s[sel]) if physical else np.polyfit(t[sel], r[sel, k], 1)[0]
    return out


def harmonics(m):
    F = np.fft.rfft(m - m.mean()) / len(m)
    return (2 * np.abs(F[1:7]) / m.mean()).tolist()


t0 = time.time()
res = dict(h=H, c_rule=C_RULE, v_A=VA)
# ---- random meshes: 2 realisations x 3 Eden seeds
V = np.zeros((len(MESH_SEEDS), len(EDEN_SEEDS), NS)); Ve = np.zeros_like(V); Vl = np.zeros_like(V)
for a, ms in enumerate(MESH_SEEDS):
    S = cap_mesh_random(R0, TH, H, seed=ms); geo = geometry(S)
    negw = int((S.K.tocoo().data[S.K.tocoo().row != S.K.tocoo().col] > 0).sum())
    res['mesh%d' % ms] = dict(n=int(S.n), edge_mean=float(S.edge_len.mean()), positive_offdiag_K=negw)
    for b, es in enumerate(EDEN_SEEDS):
        rec = run(S, geo, 100 * ms + es)
        V[a, b] = slopes(rec, 1.5, 6.0); Ve[a, b] = slopes(rec, 1.5, 3.5); Vl[a, b] = slopes(rec, 4.0, 6.0)
        print('random mesh %d seed %d: median sector speed %.4f (%.0fs)' % (ms, es, np.median(V[a, b]), time.time() - t0), flush=True)
    if a == 0:      # growth: physical radius x1.5 over the run
        recg = run(S, geo, 7, growth=lambda tt: 1.0 + 0.5 * tt / T_END)
        vg = slopes(recg, 1.5, 6.0, physical=True)
mean_all = V.mean()
sig_e2 = V.var(axis=1, ddof=1).mean()                                     # Eden noise, one run
M = V.mean(axis=1)                                                        # mesh means (3 seeds)
sig_q2 = max(0.0, M.var(axis=0, ddof=1).mean() - sig_e2 / len(EDEN_SEEDS))  # quenched mesh disorder
G = M.mean(axis=0)
sig_s2 = max(0.0, G.var(ddof=1) - sig_q2 / len(MESH_SEEDS) - sig_e2 / V.shape[0] / V.shape[1])
res['random'] = dict(c_mesh=float(C_RULE * np.median(V) / VA), speed_median=float(np.median(V)),
                     cv_direction=float(np.sqrt(sig_s2) / mean_all), cv_quenched=float(np.sqrt(sig_q2) / mean_all),
                     cv_eden_single_run=float(np.sqrt(sig_e2) / mean_all),
                     cv_total_single_run=float(V.std(axis=2).mean() / mean_all),
                     harmonic_amp_rel_grand_mean=harmonics(G),
                     early_late_ratio=float(np.median(Ve) / np.median(Vl)),
                     growth_physical_speed_ratio=float(np.median(vg) / np.median(V[0])),
                     growth_sector_cv=float(vg.std() / vg.mean()))
print('random:', res['random'], flush=True)
# ---- ring mesh control (deterministic mesh: its disorder is fixed), 3 Eden seeds
S = cap_mesh(R0, TH, H); geo = geometry(S)
Vr = np.array([slopes(run(S, geo, 500 + es), 1.5, 6.0) for es in EDEN_SEEDS])
sig_e2r = Vr.var(axis=0, ddof=1).mean(); Gr = Vr.mean(axis=0)
sig_s2r = max(0.0, Gr.var(ddof=1) - sig_e2r / len(EDEN_SEEDS))
res['ring'] = dict(n=int(S.n), c_mesh=float(C_RULE * np.median(Vr) / VA), cv_fixed_pattern=float(np.sqrt(sig_s2r) / Vr.mean()),
                   cv_eden_single_run=float(np.sqrt(sig_e2r) / Vr.mean()), harmonic_amp_rel=harmonics(Gr))
print('ring:', res['ring'], flush=True)
save('V4_random_h%g' % H, res)
print('done (%.0fs)' % (time.time() - t0))
