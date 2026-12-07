"""YA-original and YA-patched arms of V6 (spec Section 6, K1 and K3).

YA-original runs `third_party/yoshimura2025/RetinaVessels_baseFunc.run_job` exactly as shipped
(md5 cb63dadda9f85a6d4b461faf6b90ecfc, identical in all 11 figure folders).

YA-patched is the same `run_job` with one change (K3). In the shipped code `prev_tips = tips`
keeps the previous array, which is shorter than the new tip array whenever a tip branched, so
a second daughter that branches in the very next step reads `prev_tips[i]` beyond the array
(numba njit does not check bounds: undefined behaviour). The patch stores, for every tip of
the new array, the position it was placed from: the parent position for both daughters and the
old position for a moved tip. Branch direction = that tip's placement direction e±. Nothing
else differs: same rules, constants, kernels, random-number calls and their order.

Both arms are driven with the Fig. 5 settings of notebook 1_Fig5_FigS9_FigS10ab.ipynb.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np

_TP = Path(__file__).resolve().parents[2] / "third_party" / "yoshimura2025"
sys.path.insert(0, str(_TP))
import RetinaVessels_baseFunc as YB  # noqa: E402

YA_BASE_MD5 = "cb63dadda9f85a6d4b461faf6b90ecfc"
K3_EVENTS = []      # (step, tip index, len(shipped prev_tips)) of every branching by a tip that the
                    # shipped code would read beyond prev_tips; filled by run_job_patched


def fig5_setup(L=512, dx=0.1, dt=0.01, simulationLength=20000, mode=0, mask_r=250):
    """Parameters and fields exactly as cells 3-5 of notebook 1 (Fig. 5)."""
    P = dict(L=L, dx=dx, dt=dt, dt_original=dt, simulationLength=simulationLength,
             alpha=0.65, beta=0.055, uThreshold=15, u_migrationThreshold=15, regulateXi=2.0,
             p_branch=0.0025, u0=1.0, r0=dx, d0_Du_ratio=1.0, OD_point=100, p_eden=0.031,
             gamma0_r=20, mask_r=mask_r, initialTipCellDistance=10, tipCellsNum_init=10,
             branch_angle_deg=72.0, branch_moveaway=1.0, faz_R_init=10, inhibitor_diff_r=60,
             branch_distance_threshold=150.0, mode=mode)
    P['branch_angle'] = np.deg2rad(P['branch_angle_deg'] / 2)
    center = np.array([L // 2, L // 2]); OD_center = np.array([L // 2, L // 2 + P['OD_point']])
    yy, xx = np.indices((L, L)); cy, cx = center; ody, odx = OD_center
    r_od = np.sqrt((xx - odx) ** 2 + (yy - ody) ** 2)
    F = dict(center=center, OD_center=OD_center,
             oxygen_OD_base=np.exp(-(r_od / P['initialTipCellDistance']) ** 2) * P['uThreshold'],
             gamma_instant_init=(r_od < P['gamma0_r']).astype(np.uint8),
             mask=(np.sqrt((xx - cx) ** 2 + (yy - cy) ** 2) < P['mask_r']).astype(np.uint8))
    dc = np.sqrt((xx - cx) ** 2 + (yy - cy) ** 2)
    coef = 1.0 / ((P['inhibitor_diff_r'] / P['faz_R_init']) ** 2 - 1.0)
    F['inhibitor'] = P['p_eden'] * np.exp(coef * (1.0 - (dc / P['faz_R_init']) ** 2))
    F['kernel_fft'] = np.fft.fft2(YB.make_oxygenKernel(P['d0_Du_ratio'], P['u0'], P['r0'], L, dx))
    return P, F


def fig5_seed(seq, P):
    """Notebook 1 passes random_seed_num=None, so run_job seeds np.random with
    seq + int(alpha*1000) + int(beta*1000) = 705 + seq for Fig. 5."""
    return seq + int(P['alpha'] * 1000) + int(P['beta'] * 1000)


def run_job_patched(random_seed_num, alpha, beta, seq, L, dt, dx, dt_original, simulationLength,
                    u_migrationThreshold, regulateXi, uThreshold, p_branch, branch_angle, branch_moveaway,
                    kernel_fft, oxygen_OD_base, gamma_instant_init, mask, p_eden, inhibitor, memory_frame,
                    memory_perFrame, initialTipCellDistance, tipCellsNum_init, OD_center, mode,
                    branch_save_flag, memory_save_flag):
    """Copy of YB.run_job; the only change is marked K3."""
    if not random_seed_num == None:  # noqa: E711  (as shipped)
        np.random.seed(random_seed_num)
    else:
        np.random.seed(seq + int(alpha * 1000) + int(beta * 1000))
    tips, cells, oxy = YB.init_state(L, OD_center, initialTipCellDistance, tipCellsNum_init, kernel_fft, oxygen_OD_base)
    gamma = gamma_instant_init.copy()
    if branch_save_flag:
        branches = []; tip2branch = []
        for k in range(len(tips)):
            branches.append({'x': [tips[k, 1]], 'y': [tips[k, 0]], 'flag': [0]})
            tip2branch.append(len(branches) - 1)
        tip2branch = np.array(tip2branch)
    prev_tips = tips.copy()
    n_prev_shipped = len(tips)          # length of prev_tips in the shipped code (diagnostic only)
    K3_EVENTS.clear()
    branch_count = 0; low_oxy_steps = 0
    if memory_save_flag:
        cells_memory = np.zeros((memory_frame + 1, L, L)); cells_memory[0] = cells.copy()
    if mode == 1:
        for t in range(simulationLength):
            rand_field = np.random.rand(L, L)
            gamma = YB.eden_step_numba(gamma, mask, p_eden, inhibitor, rand_field, dt, dt_original)
        if memory_save_flag:
            gamma_memory = gamma.copy()
    elif mode == 0 and memory_save_flag:
        gamma_memory = np.zeros((memory_frame + 1, L, L)); gamma_memory[0] = gamma.copy()
    for t in range(simulationLength):
        rand_field = np.random.rand(L, L)
        if mode == 0:
            gamma = YB.eden_step_numba(gamma, mask, p_eden, inhibitor, rand_field, dt, dt_original)
        N = len(tips)
        rt, rb, ru = np.random.rand(N), np.random.rand(N), np.random.rand(N)
        child_pos, child_count, parent_branch = YB.move_and_branch_batch(
            tips, prev_tips, oxy, gamma, alpha, beta, dt, dx, u_migrationThreshold, regulateXi, uThreshold,
            p_branch, branch_angle, branch_moveaway, rt, rb, ru)
        branch_count += int(np.sum(parent_branch))
        for i in np.flatnonzero(parent_branch[n_prev_shipped:]) + n_prev_shipped:
            K3_EVENTS.append((t, int(i), n_prev_shipped))
        tips_int_y = np.mod(np.rint(tips[:, 0]).astype(int), L)
        tips_int_x = np.mod(np.rint(tips[:, 1]).astype(int), L)
        low_oxy_steps += int(np.sum(oxy[tips_int_y, tips_int_x] < uThreshold))
        new_tips, new_tip2 = [], []
        for i in range(N):
            c1y, c1x = child_pos[i, 0]
            new_tips.append([c1y, c1x])
            if branch_save_flag:
                bidx = tip2branch[i]
                branches[bidx]['y'].append(c1y); branches[bidx]['x'].append(c1x)
                branches[bidx]['flag'].append(int(parent_branch[i])); new_tip2.append(bidx)
        for i in range(N):
            if child_count[i] == 2:
                c2y, c2x = child_pos[i, 1]
                new_tips.append([c2y, c2x])
                if branch_save_flag:
                    cur_len = len(branches[tip2branch[i]]['x'])
                    branches.append({'x': [np.nan] * (cur_len - 1) + [c2x], 'y': [np.nan] * (cur_len - 1) + [c2y],
                                     'flag': [0] * (cur_len - 1) + [0]})
                    new_tip2.append(len(branches) - 1)
        new_tips = np.array(new_tips)
        ys = np.mod(np.rint(new_tips[:, 0]).astype(int), L); xs = np.mod(np.rint(new_tips[:, 1]).astype(int), L)
        YB.scatter_cells_ones(cells, ys, xs)
        # ---- K3: placement origin of every tip of new_tips (old position, or the parent's for a daughter)
        prev_tips = np.concatenate([tips, tips[child_count == 2]], axis=0)
        # ---- (shipped code: prev_tips = tips)
        n_prev_shipped = len(tips)
        tips = new_tips
        if branch_save_flag:
            tip2branch = np.array(new_tip2)
        oxy = np.fft.ifft2(np.fft.fft2(cells) * kernel_fft).real + oxygen_OD_base
        if memory_save_flag and (t + 1) % memory_perFrame == 0:
            cells_memory[(t + 1) // memory_perFrame] = cells.copy()
            if mode == 0:
                gamma_memory[(t + 1) // memory_perFrame] = gamma.copy()
    if not branch_save_flag:
        branches = []
    if not memory_save_flag:
        cells_memory = np.zeros((L, L)); gamma_memory = np.zeros((L, L))
    return (branches, cells, branch_count, low_oxy_steps, cells_memory, gamma_memory)


def run_ya(arm, seq, mode, simulationLength=20000, memory_frame=20, L=512, mask_r=250, random_seed_num=None):
    """Fig. 5 defaults; Fig. 4 is L=1024, mask_r=500, random_seed_num=6 (notebook values)."""
    """Run one Fig. 5 realisation of arm 'YA-original' or 'YA-patched'. Returns a dict."""
    P, F = fig5_setup(L=L, simulationLength=simulationLength, mode=mode, mask_r=mask_r)
    fn = YB.run_job if arm == 'YA-original' else run_job_patched
    seed = fig5_seed(seq, P) if random_seed_num is None else random_seed_num
    branches, cells, bc, lo, cm, gm = fn(
        random_seed_num, P['alpha'], P['beta'], seq, L, P['dt'], P['dx'], P['dt_original'], simulationLength,
        P['u_migrationThreshold'], P['regulateXi'], P['uThreshold'], P['p_branch'], P['branch_angle'],
        P['branch_moveaway'], F['kernel_fft'], F['oxygen_OD_base'], F['gamma_instant_init'], F['mask'],
        P['p_eden'], F['inhibitor'], memory_frame, simulationLength // memory_frame,
        P['initialTipCellDistance'], P['tipCellsNum_init'], F['OD_center'], mode, True, True)
    if mode == 1:          # support is complete before vessels start; same frame for every snapshot
        gm = np.repeat(np.asarray(gm)[None], memory_frame + 1, axis=0)
    return dict(arm=arm, mode=mode, seq=seq, bio_seed=seed,
                k3_events=list(K3_EVENTS) if arm == 'YA-patched' else None, rng='numpy.random legacy MT19937',
                cells=np.asarray(cells, np.uint8), cells_frames=np.asarray(cm, np.uint8),
                support_frames=np.asarray(gm, np.uint8), frame_every=simulationLength // memory_frame,
                branches=branches, branch_count=int(bc), low_oxy_steps=int(lo),
                center=F['center'], OD_center=F['OD_center'], params=P)
