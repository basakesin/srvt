"""Clean-room MY-fixed, planar (spec Section 6; V6 arm 'MY-fixed').

Written from the frozen rules and constants, not from the authors' source. Rules:
  support   synchronous 4-neighbour Eden growth inside the mask, per-step probability
            p_eden (1 - C(r)), C(r) = exp(k (1 - (r/rho_FAZ)^2)), k = 1/((d_inh/rho_FAZ)^2 - 1);
            mode '+' grows support and vessels together; mode '-' (negative control) runs the same
            number of Eden steps first, then vessels on the finished support.
  field     u = K * cells + u_OD, K = K0(sqrt(d0/Du) r)/K0(sqrt(d0/Du) r0), K(r < r0) = u0 (FFT,
            periodic), u_OD = u_thr exp(-(r_OD/r_init)^2).
  motion    x += dt gamma xi(u) (alpha e(theta) - beta grad u)/dx, theta ~ U(0, 2pi), xi = 1 for
            u < u_m else exp(-(u - u_m)/k_xi), gamma = support at the rounded tip cell.
  branching if u < u_thr, with probability p_branch: two daughters at distance 1 cell in directions
            theta0 +- theta_br/2 + psi, psi ~ U(-(pi/2 + theta_br/2), pi/2 + theta_br/2) (code range).
            theta0 = direction of the tip's last displacement (atan2(0, 0) = 0 when it did not move);
            for a daughter, its placement direction e+- (K3: the one deliberate departure from the
            shipped code, whose value for a second daughter is undefined).
Random numbers come from numpy Generator(PCG64) seeded by SeedSequence(bio_seed): the arm is
distributionally, not bitwise, comparable with the YA arms.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import numpy as np
from scipy.special import k0


@dataclass(frozen=True)
class Fig5Config:
    L: int = 512
    dx: float = 0.1
    dt: float = 0.01
    steps: int = 20_000
    alpha: float = 0.65
    beta: float = 0.055
    u_thr: float = 15.0
    u_mig: float = 15.0
    k_xi: float = 2.0
    p_branch: float = 0.0025
    screen_ratio: float = 1.0
    u0: float = 1.0
    r0: float = 0.1
    od_offset: int = 100
    p_eden: float = 0.031
    support_r0: float = 20.0
    mask_r: float = 250.0
    tip_r0: float = 10.0
    n_tips: int = 10
    branch_angle_deg: float = 72.0
    psi_half_deg: float | None = None       # None: code range pi/2 + theta_br/2 (126 deg); 54: paper range
    moveaway: float = 1.0
    faz_r: float = 10.0
    d_inh: float = 60.0


def kernel(cfg):
    i = np.arange(cfg.L) - cfg.L // 2
    i = np.roll(i, cfg.L // 2)
    yy, xx = np.meshgrid(i, i, indexing='ij')
    r = np.hypot(xx * cfg.dx, yy * cfg.dx)
    lam = np.sqrt(cfg.screen_ratio)
    K = np.full(r.shape, cfg.u0)
    out = r >= cfg.r0
    K[out] = cfg.u0 * k0(lam * r[out]) / k0(lam * cfg.r0)
    return K


def setup(cfg):
    L = cfg.L
    fov = np.array([L // 2, L // 2], float)
    disc = np.array([L // 2, L // 2 + cfg.od_offset], float)
    y, x = np.indices((L, L), dtype=float)
    r_disc = np.hypot(y - disc[0], x - disc[1])
    r_fov = np.hypot(y - fov[0], x - fov[1])
    u_od = cfg.u_thr * np.exp(-(r_disc / cfg.tip_r0) ** 2)
    support = r_disc < cfg.support_r0
    mask = r_fov < cfg.mask_r
    kk = 1.0 / ((cfg.d_inh / cfg.faz_r) ** 2 - 1.0)
    C = np.exp(kk * (1.0 - (r_fov / cfg.faz_r) ** 2))
    p_eden = cfg.p_eden * (1.0 - C)                      # <= 0 inside the FAZ core: never occupied
    a = np.arange(cfg.n_tips) * 2 * np.pi / cfg.n_tips
    tips = np.c_[disc[0] + cfg.tip_r0 * np.sin(a), disc[1] + cfg.tip_r0 * np.cos(a)]
    return fov, disc, u_od, support, mask, p_eden, tips


def eden(support, mask, p, rng):
    nb = np.roll(support, 1, 0) | np.roll(support, -1, 0) | np.roll(support, 1, 1) | np.roll(support, -1, 1)
    cand = np.flatnonzero((~support & nb & mask).ravel())
    if cand.size:
        take = rng.random(cand.size) < p.ravel()[cand]
        support.ravel()[cand[take]] = True
    return support


def run(cfg: Fig5Config, mode: str, bio_seed: int, frame_every: int = 1000, rng=None):
    """mode '+' or '-'. Returns cells, support/cell frames, tip trajectory records and counters."""
    if rng is None:                                       # rng may be replaced for replay tests
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(bio_seed)))
    L = cfg.L
    fov, disc, u_od, support, mask, p_eden, tips = setup(cfg)
    if mode == '-':
        for _ in range(cfg.steps):
            support = eden(support, mask, p_eden, rng)
    Kf = np.fft.rfft2(kernel(cfg))
    cells = np.zeros((L, L), np.uint8)
    cells[np.rint(tips[:, 0]).astype(int) % L, np.rint(tips[:, 1]).astype(int) % L] = 1
    u = np.fft.irfft2(np.fft.rfft2(cells) * Kf, s=(L, L)) + u_od
    heading = np.zeros(len(tips))                         # atan2(0, 0): tips start with no displacement
    half = np.deg2rad(cfg.branch_angle_deg / 2)
    # trajectory records: rec[i] = record id of tip i; log chunks of (record, step, y, x, flag)
    rec = np.arange(len(tips)); n_rec = len(tips)
    log = [np.c_[rec, np.zeros(len(tips)), tips, np.zeros(len(tips))]]
    nf = cfg.steps // frame_every
    cframes = np.zeros((nf + 1, L, L), np.uint8); sframes = np.zeros((nf + 1, L, L), np.uint8)
    cframes[0] = cells; sframes[0] = support
    n_branch = 0; low_oxy = 0
    for t in range(cfg.steps):
        if mode == '+':
            support = eden(support, mask, p_eden, rng)
        n = len(tips)
        iy = (tips[:, 0] + 0.5).astype(int) % L; ix = (tips[:, 1] + 0.5).astype(int) % L
        ut = u[iy, ix]
        g = support[iy, ix].astype(float)
        xi = np.where(ut < cfg.u_mig, 1.0, np.exp(-(ut - cfg.u_mig) / cfg.k_xi))
        gy = (u[(iy + 1) % L, ix] - u[(iy - 1) % L, ix]) / (2 * cfg.dx)
        gx = (u[iy, (ix + 1) % L] - u[iy, (ix - 1) % L]) / (2 * cfg.dx)
        th = rng.uniform(0.0, 2 * np.pi, n)
        moved = np.c_[(tips[:, 0] + cfg.dt * g * xi * (cfg.alpha * np.sin(th) - cfg.beta * gy) / cfg.dx) % L,
                      (tips[:, 1] + cfg.dt * g * xi * (cfg.alpha * np.cos(th) - cfg.beta * gx) / cfg.dx) % L]
        low = ut < cfg.u_thr
        low_oxy += int(low.sum())
        br = low & (rng.random(n) < cfg.p_branch)
        psi_max = (np.pi / 2 + half) if cfg.psi_half_deg is None else np.deg2rad(cfg.psi_half_deg)
        psi = rng.uniform(-psi_max, psi_max, n)
        a1 = heading + half + psi; a2 = heading - half + psi
        c1 = np.c_[(tips[:, 0] + cfg.moveaway * np.sin(a1)) % L, (tips[:, 1] + cfg.moveaway * np.cos(a1)) % L]
        c2 = np.c_[(tips[:, 0] + cfg.moveaway * np.sin(a2)) % L, (tips[:, 1] + cfg.moveaway * np.cos(a2)) % L]
        first = np.where(br[:, None], c1, moved)
        d = first - tips
        new_heading = np.where(br, a1, np.arctan2(d[:, 0], d[:, 1]))
        kb = np.flatnonzero(br)
        new_tips = np.vstack([first, c2[kb]])
        heading = np.concatenate([new_heading, a2[kb]])
        new_rec = np.arange(n_rec, n_rec + kb.size); n_rec += kb.size
        log.append(np.c_[rec, np.full(n, t + 1), first, br.astype(float)])
        if kb.size:
            log.append(np.c_[new_rec, np.full(kb.size, t + 1), c2[kb], np.zeros(kb.size)])
        rec = np.concatenate([rec, new_rec])
        n_branch += kb.size
        tips = new_tips
        cells[np.rint(tips[:, 0]).astype(int) % L, np.rint(tips[:, 1]).astype(int) % L] = 1
        u = np.fft.irfft2(np.fft.rfft2(cells) * Kf, s=(L, L)) + u_od
        if (t + 1) % frame_every == 0:
            cframes[(t + 1) // frame_every] = cells; sframes[(t + 1) // frame_every] = support
    log = np.vstack(log)
    return dict(cells=cells, cells_frames=cframes, support_frames=sframes, frame_every=frame_every,
                records=records_from_log(log), branch_count=n_branch, low_oxy_steps=low_oxy,
                center=fov.astype(int), OD_center=disc.astype(int), config=asdict(cfg),
                rng='numpy Generator PCG64(SeedSequence(bio_seed))', bio_seed=bio_seed)


def records_from_log(log):
    """Group (record, step, y, x, flag) rows into per-record (start_step, yx, flags), time-ordered."""
    o = np.lexsort((log[:, 1], log[:, 0]))
    log = log[o]
    ids, starts = np.unique(log[:, 0].astype(np.int64), return_index=True)
    ends = np.r_[starts[1:], len(log)]
    return [(int(log[s, 1]), log[s:e, 2:4].astype(np.float32), log[s:e, 4].astype(np.int8))
            for s, e in zip(starts, ends)]
