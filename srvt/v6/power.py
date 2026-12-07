"""K4 equivalence decisions and joint power for independent arms (spec Section 6, K4).

Decision per statistic j: the 90% CI of the mean difference (test - reference) must lie inside
+-margin_j, margin_j = 0.20 SD_ref,j (SD of the reference arm in the pilot, fixed before the formal
runs). Joint pass: every critical statistic passes and at least 90% of the remaining ones pass.
Power: probability of a joint pass with n runs per arm when the arms are equivalent (true
difference delta_j, default 0). The pilot's uncertainty about variances and correlations is carried
by bootstrapping the pilot runs within each arm; each bootstrap draw is one plausible truth.
"""
from __future__ import annotations

import numpy as np
from scipy import stats as sst

MARGIN_SD = 0.20
Z90 = sst.norm.ppf(0.95)


def tost(x, y, margin):
    """x: test runs, y: reference runs (n, p). Returns diff, CI low/high, decision codes
    ('pass', 'inconclusive', 'non-equivalent'), normalised RMSE and bias."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    out = []
    for j in range(x.shape[1]):
        a = x[:, j][np.isfinite(x[:, j])]; b = y[:, j][np.isfinite(y[:, j])]
        d = a.mean() - b.mean()
        va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
        se = np.sqrt(va + vb)
        df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)) if se > 0 else np.inf
        t = sst.t.ppf(0.95, df) if np.isfinite(df) else Z90
        lo, hi = d - t * se, d + t * se
        m = margin[j]
        code = 'pass' if (lo > -m and hi < m) else ('non-equivalent' if (lo >= m or hi <= -m) else 'inconclusive')
        sdr = b.std(ddof=1)
        # rms_dev_sd: RMS deviation of test runs from the reference mean, in reference SD. For
        # independent arms it is about 1 even when the two distributions are identical; it is a
        # spread diagnostic, not a paired numerical error.
        out.append(dict(diff=d, lo=lo, hi=hi, margin=m, decision=code, diff_sd=d / sdr if sdr > 0 else np.nan,
                        rms_dev_sd=np.sqrt(np.mean((a - b.mean()) ** 2)) / sdr if sdr > 0 else np.nan))
    return out


def joint_pass(decisions, critical):
    crit = [d == 'pass' for d, c in zip(decisions, critical) if c]
    rest = [d == 'pass' for d, c in zip(decisions, critical) if not c]
    return all(crit) and (np.mean(rest) >= 0.9 if rest else True)


def power(X, Y, critical, n, sd_ref=None, delta_sd=0.0, n_boot=200, n_sim=400, seed=0):
    """X, Y: pilot runs of test and reference arm (n_pilot, p), NaN-free columns.
    Returns (power, per-statistic marginal pass probability)."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, float); Y = np.asarray(Y, float); critical = np.asarray(critical, bool)
    sd_ref = Y.std(axis=0, ddof=1) if sd_ref is None else np.asarray(sd_ref)
    margin = MARGIN_SD * sd_ref
    delta = delta_sd * sd_ref
    p = X.shape[1]; nx, ny = len(X), len(Y)
    wins = 0; marg = np.zeros(p); total = 0
    for b in range(n_boot):
        Xb = X[rng.integers(0, nx, nx)]; Yb = Y[rng.integers(0, ny, ny)]
        Rx = (Xb - Xb.mean(0)) / np.sqrt(nx - 1); Ry = (Yb - Yb.mean(0)) / np.sqrt(ny - 1)
        se = np.sqrt((Rx ** 2).sum(0) / n + (Ry ** 2).sum(0) / n)
        # difference of means of n new runs per arm: MVN with covariance (Sx + Sy)/n
        zx = rng.standard_normal((n_sim, nx)); zy = rng.standard_normal((n_sim, ny))
        d = delta + (zx @ Rx - zy @ Ry) / np.sqrt(n)
        ok = (np.abs(d) + Z90 * se[None, :]) < margin[None, :]
        good = ok[:, critical].all(1) & (ok[:, ~critical].mean(1) >= 0.9 if (~critical).any() else True)
        wins += good.sum(); marg += ok.sum(0); total += n_sim
    return wins / total, marg / total


def _sim_pass(X, Y, critical, n, sd_ref, delta_sd, rng, n_sim):
    nx, ny = len(X), len(Y)
    margin = MARGIN_SD * sd_ref; delta = delta_sd * sd_ref
    Xb = X[rng.integers(0, nx, nx)]; Yb = Y[rng.integers(0, ny, ny)]
    # bootstrap samples come from the empirical distribution, whose variance is (n-1)/n of the
    # unbiased estimate: rescale so each draw is centred on the pilot's unbiased variance
    Rx = (Xb - Xb.mean(0)) / np.sqrt(nx - 1) * np.sqrt(nx / (nx - 1))
    Ry = (Yb - Yb.mean(0)) / np.sqrt(ny - 1) * np.sqrt(ny / (ny - 1))
    se = np.sqrt((Rx ** 2).sum(0) / n + (Ry ** 2).sum(0) / n)
    d = delta + (rng.standard_normal((n_sim, nx)) @ Rx - rng.standard_normal((n_sim, ny)) @ Ry) / np.sqrt(n)
    ok = (np.abs(d) + Z90 * se[None, :]) < margin[None, :]
    rest = ~critical
    return ok[:, critical].all(1) & ((ok[:, rest].mean(1) >= 0.9) if rest.any() else True)


def joint_power(groups, n, delta_sd=0.0, n_boot=200, n_sim=400, seed=0):
    """groups: list of (X, Y, critical, sd_ref), one per astrocyte mode. The test passes only if
    every group passes; modes are independent runs. Returns (joint power, power per group)."""
    rng = np.random.default_rng(seed)
    joint = 0.0; each = np.zeros(len(groups))
    for b in range(n_boot):
        P = [_sim_pass(np.asarray(X, float), np.asarray(Y, float), np.asarray(c, bool), n, np.asarray(sd), delta_sd, rng, n_sim)
             for X, Y, c, sd in groups]
        joint += np.mean(np.all(P, axis=0)); each += [p.mean() for p in P]
    return joint / n_boot, each / n_boot


def runs_for_power(X, Y, critical, target=0.9, grid=(200, 300, 400, 500, 600, 700, 800, 900, 1000, 1200, 1400, 1600, 2000),
                   **kw):
    rows = []
    for n in grid:
        pw, _ = power(X, Y, critical, n, **kw)
        rows.append((n, pw))
        if pw >= target and len(rows) > 1 and rows[-2][1] >= target:
            break
    n_req = next((n for n, pw in rows if pw >= target), None)
    return n_req, rows
