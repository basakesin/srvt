"""V5 — random direction and geodesic steps (spec Section 5).
(a) 10^4 field-free tips, kappa = 0, started at the disc point D of a sphere (R = 8 mm): mean Log_D
    displacement within 3 SE of zero, and E[cos angle(D, X_N)] = cos(delta/R)^N (exact for isotropic
    Markov steps on a sphere). Production step (MY-fixed: alpha 0.325 mm/day x 0.21 h, 20,000 steps)
    and a stress step (0.05 mm, 2,000 steps).
(b) Heading increments measured independently from the trajectory (previous heading transported by
    repeated small projections, then the signed angle to the new heading): kappa = 0 uniform and
    uncorrelated; kappa > 0 gives E[cos] = I1/I0 and E[sin] = 0.
(c) No turning: a tip stays on its great circle and lands on Exp_D(N delta u0).
(d) Tangent step + projection versus exact Exp: end-point error against delta^3/(3R^2), largest
    displacement = probe 0.2 l_D at the upper l_D bound (0.4 mm); criterion 1e-3 mm."""
import time
import numpy as np
from scipy import stats, special
from common import save
from srvt3 import geodesic as G

R = 8.0
D = np.array([R * np.sin(4.4 / R), 0.0, R * np.cos(4.4 / R)])
rng = np.random.default_rng(5)
res = {}
t0 = time.time()


def walk(n_tips, n_steps, delta, kappa=0.0, record=0):
    X = np.repeat(D[None], n_tips, axis=0)
    e1, e2 = G.tangent_frame(X, R)
    th = rng.uniform(-np.pi, np.pi, n_tips)
    U = np.cos(th)[:, None] * e1 + np.sin(th)[:, None] * e2
    traj = []
    for k in range(n_steps):
        V = delta * U
        if k < record:
            traj.append((X.copy(), V.copy(), U.copy()))
        X, U = G.heading_step(X, V, U, kappa, rng, R)
    if record:
        traj.append((X.copy(), None, U.copy()))
    return X, traj


# ---- (a) unbiasedness and spherical diffusion
d1, d2 = G.tangent_frame(D[None], R)
for name, delta, n_steps in [('production', 0.325 * 0.21 / 24, 20000), ('stress', 0.05, 2000)]:
    X, _ = walk(10000, n_steps, delta)
    Lg = G.log_map(D, X, R)
    xy = np.c_[Lg @ d1[0], Lg @ d2[0]]
    m, se = xy.mean(0), xy.std(0, ddof=1) / np.sqrt(len(xy))
    cosang = X @ D / R ** 2
    pred = np.cos(delta / R) ** n_steps
    z_cos = (cosang.mean() - pred) / (cosang.std(ddof=1) / np.sqrt(len(X)))
    rms = np.sqrt((xy ** 2).sum(1).mean())
    res['a_' + name] = dict(delta_mm=delta, steps=n_steps, mean_xy_over_se=(m / se).tolist(),
                            rms_mm=float(rms), z_cos_vs_exact=float(z_cos),
                            one_minus_cos_measured=float(1 - cosang.mean()), one_minus_cos_exact=float(1 - pred))
    print('(a) %s: mean/SE = %.2f, %.2f; RMS %.3f mm; z(E cos vs cos(a)^N) = %.2f (%.0fs)' % (
        name, m[0] / se[0], m[1] / se[1], rms, z_cos, time.time() - t0), flush=True)


# ---- (b) heading increments, measured with an independent transport (20 sub-steps of projection)
def measured_increments(traj):
    out = []
    for (X, V, U), (Xn, _, Un) in zip(traj[:-1], traj[1:]):
        W, Y = U.copy(), X.copy()
        for _ in range(20):                                   # Levi-Civita transport by small projections
            Y, _ = G.proj_step(Y, V / 20, R)
            n = Y / R
            W = W - np.einsum('ij,ij->i', W, n)[:, None] * n
            W /= np.linalg.norm(W, axis=1)[:, None]
        Y = Xn                                                # end exactly at the new point
        n = Y / R
        W = W - np.einsum('ij,ij->i', W, n)[:, None] * n; W /= np.linalg.norm(W, axis=1)[:, None]
        s = np.einsum('ij,ij->i', np.cross(W, Un), n); c = np.einsum('ij,ij->i', W, Un)
        out.append(np.arctan2(s, c))
    return np.concatenate(out)


res['b'] = {}
for kappa in [0.0, 0.5, 2.0, 8.0, 32.0]:
    _, traj = walk(10000, 12, 0.05, kappa, record=11)
    psi = measured_increments(traj)
    n = len(psi)
    c, s = np.cos(psi), np.sin(psi)
    rho = special.i1(kappa) / special.i0(kappa) if kappa > 0 else 0.0
    z_c = (c.mean() - rho) / (c.std(ddof=1) / np.sqrt(n)); z_s = s.mean() / (s.std(ddof=1) / np.sqrt(n))
    entry = dict(n=n, mean_cos=float(c.mean()), rho_theory=float(rho), z_cos=float(z_c), z_sin=float(z_s))
    if kappa == 0:
        entry['ks_uniform_p'] = float(stats.kstest((psi + np.pi) / (2 * np.pi), 'uniform').pvalue)
        # lag-1 dependence of successive increments of the same tip
        P = psi.reshape(-1, 10000)
        entry['lag1_corr_cos'] = float(np.corrcoef(np.cos(P[:-1]).ravel(), np.cos(P[1:]).ravel())[0, 1])
        entry['lag1_corr_sin'] = float(np.corrcoef(np.sin(P[:-1]).ravel(), np.sin(P[1:]).ravel())[0, 1])
        entry['lag1_se'] = float(1 / np.sqrt(P[:-1].size))
    res['b']['kappa=%g' % kappa] = entry
    print('(b) kappa=%g: E cos %.4f vs %.4f (z %.2f), z sin %.2f %s (%.0fs)' % (
        kappa, c.mean(), rho, z_c, z_s, {k: round(v, 4) for k, v in entry.items() if k in ('ks_uniform_p', 'lag1_corr_cos', 'lag1_corr_sin')},
        time.time() - t0), flush=True)

# ---- (c) straightness without turning
X = D[None].copy(); u0 = G.tangent_frame(X, R)[0]; U = u0.copy(); n0 = np.cross(X[0] / R, u0[0])
dev = 0.0
for k in range(10000):
    X, U = G.exp_step(X, 0.05 * U, R)
    dev = max(dev, abs(X[0] @ n0))
Xe = G.exp_step(D[None], 10000 * 0.05 * u0, R)[0]
res['c'] = dict(max_offplane_mm=float(dev), endpoint_err_mm=float(np.linalg.norm(X - Xe)), path_mm=500.0)
print('(c) great circle: max off-plane %.2e mm, end point vs Exp_D(N delta u0) %.2e mm' % (dev, np.linalg.norm(X - Xe)))

# ---- (d) projection shortcut versus Exp
res['d'] = {}
deltas = np.logspace(-3, np.log10(0.4), 25)
for RR in [8.0, 12.0]:
    Xs = np.repeat(np.array([[0.0, 0.0, RR]]), len(deltas), axis=0)
    u = np.repeat(np.array([[1.0, 0.0, 0.0]]), len(deltas), axis=0)
    e, _ = G.exp_step(Xs, deltas[:, None] * u, RR)
    p, _ = G.proj_step(Xs, deltas[:, None] * u, RR)
    err = np.linalg.norm(e - p, axis=1)
    ratio = err / (deltas ** 3 / (3 * RR ** 2))
    res['d']['R=%g' % RR] = dict(delta=deltas.tolist(), err=err.tolist(), ratio_to_delta3_over_3R2=ratio.tolist(),
                                 err_at_0p4mm=float(err[-1]))
    print('(d) R=%g: err(0.4 mm) = %.2e mm; err / (delta^3/3R^2) in [%.3f, %.3f]' % (RR, err[-1], ratio.min(), ratio.max()))
save('V5_kinematics', res)
print('done (%.0fs)' % (time.time() - t0))
