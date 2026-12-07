"""V6 run worker: pilot, variance pilot, replay check and formal runs (spec K4).

One task = (arm, mode, index). Output per task, in the output folder:
  <arm>_<mode>_<index>.npz   final mask, frames every 500 steps, extent series (every 100 steps),
                             the trajectory piece table (reproduces the strip and exploratory
                             statistics exactly), optionally the full tip trajectories
  <arm>_<mode>_<index>.json  provenance (spec hash, code version, seeds), timing, raw statistics,
                             SHA-256 of final mask, all 100-step mask and support frames, pieces
Arms: YA-original, YA-patched (authors' code), MY-fixed (clean room), MY-replay (clean room driven by
the authors' random numbers; must equal YA-patched exactly).
Restart: a task is skipped only if its json is valid for the current settings (parsable, same spec
hash, statistics revision, steps, arm/mode/index, seed, npz present); otherwise it is rerun and the
old files are kept with the suffix .invalid.

Seeds: YA arms and MY-replay use the notebook rule np.random.seed(705 + index), the same in both
modes (the authors' Fig. 5 design). MY-fixed: pilot indices 0-19 keep the recorded rule
3,000,000 + 1000*[mode -] + index; indices >= 20 use SeedSequence([3_000_000, mode_id, index]),
mode_id 0 for '+' and 1 for '-', so modes can never share a stream.

    python -m srvt.v6.pilot --arms YA-patched MY-fixed --modes + - --start 40 --n 1000 --jobs 8 --out results/v6_formal
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

ARMS = ('YA-original', 'YA-patched', 'MY-fixed', 'MY-replay')
MY_SEED_BASE = 3_000_000
PILOT_N = 20


def task_name(arm, mode, i):
    return '%s_%s_%03d' % (arm, 'plus' if mode == '+' else 'minus', i)


def my_seed(mode, i):
    """Seed of a MY-fixed run: int for the recorded pilot (0-19), entropy list afterwards."""
    if i < PILOT_N:
        return MY_SEED_BASE + (0 if mode == '+' else 1000) + i
    return [MY_SEED_BASE, 0 if mode == '+' else 1, int(i)]


FORMAL_START = 40
YA_MINUS_OFFSET = 1_000_000


def ya_seq(mode, i):
    """Notebook 'seq' of a YA / MY-replay run (seed = 705 + seq). Pilot indices (< 40) keep the
    authors' rule, the same seq in both modes. Formal indices in mode '-' are offset by 1,000,000,
    so the two modes of the formal bank never share a seed."""
    return i + YA_MINUS_OFFSET if (mode == '-' and i >= FORMAL_START) else i


def expected_seed(arm, mode, i):
    return my_seed(mode, i) if arm == 'MY-fixed' else 705 + ya_seq(mode, i)


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def valid_record(out, arm, mode, i, steps):
    """True if a finished task's files are complete and match the current settings."""
    from srvt import provenance
    from srvt.v6 import stats
    name = task_name(arm, mode, i); j = Path(out) / (name + '.json'); z = Path(out) / (name + '.npz')
    if not j.exists():
        return False
    try:
        r = json.loads(j.read_text())
        ok = (r.get('spec_sha256') == provenance.spec_hash() and r.get('statistics_revision') == stats.REVISION
              and r.get('source_manifest_sha256') == provenance.source_manifest()[0]
              and r.get('steps') == steps and r.get('arm') == arm and r.get('astrocyte_mode') == mode
              and r.get('index') == i and r.get('bio_seed') == expected_seed(arm, mode, i)
              and isinstance(r.get('statistics'), dict) and z.exists() and z.stat().st_size > 0)
    except (ValueError, OSError):
        ok = False
    if not ok:
        for p in (j, z):
            if p.exists():
                p.rename(p.with_name(p.name + '.invalid'))
    return ok


def run_task(arm, mode, i, out, steps=20000, frame_every=100, save_every=500, save_trajectories=False):
    from srvt import provenance
    from srvt.v6 import stats
    out = Path(out); out.mkdir(parents=True, exist_ok=True); name = task_name(arm, mode, i)
    if valid_record(out, arm, mode, i, steps):
        return name, 'skipped'
    manifest = provenance.source_manifest()[0]          # code as loaded at the start of the task
    t0 = time.time()
    if arm == 'MY-fixed':
        from srvt.v6 import my_fixed
        seed = my_seed(mode, i)
        o = my_fixed.run(my_fixed.Fig5Config(steps=steps), mode, seed, frame_every=frame_every)
    elif arm == 'MY-replay':
        from srvt.v6 import replay
        seed = 705 + ya_seq(mode, i)
        o = replay.run(ya_seq(mode, i), mode, steps=steps, frame_every=frame_every)
    else:
        from srvt.v6 import ya_arms
        o = ya_arms.run_ya(arm, ya_seq(mode, i), 0 if mode == '+' else 1, simulationLength=steps,
                           memory_frame=steps // frame_every)
        o['records'] = stats.records_from_ya(o.pop('branches'))
        seed = o['bio_seed']
    t_sim = time.time() - t0
    st = stats.run_statistics(o)
    t_all = time.time() - t0
    hashes = dict(cells=sha(o['cells'].astype(np.uint8)), cells_frames=sha(np.asarray(o['cells_frames'], np.uint8)),
                  support_frames=sha(np.asarray(o['support_frames'], np.uint8)),
                  pieces_rounded_1e4=sha(np.round(o['pieces'], 4)))
    rec = provenance.record('V6/' + arm, bio_seed=seed, obs_seed=None, mesh_id='planar-grid-512-dx0.1',
                            source_manifest_sha256=manifest,
                            statistics_revision=stats.REVISION, frame_every_stats=frame_every,
                            arm=arm, astrocyte_mode=mode, index=i, steps=steps, rng=o['rng'],
                            seconds_simulation=t_sim, seconds_total=t_all, hashes=hashes,
                            k3_events=None if o.get('k3_events') is None else [list(e) for e in o['k3_events']],
                            statistics={k: (None if not np.isfinite(v) else float(v)) for k, v in st.items()})
    k = save_every // frame_every
    extra = {}
    if save_trajectories:
        R = o['records']
        extra = dict(traj_start=np.array([r[0] for r in R], np.int32), traj_len=np.array([len(r[1]) for r in R], np.int32),
                     traj_yx=np.concatenate([r[1] for r in R]).astype(np.float32),
                     traj_flag=np.concatenate([r[2] for r in R]).astype(np.int8))
    np.savez_compressed(out / (name + '.npz'), cells=o['cells'], cells_frames=o['cells_frames'][::k],
                        support_frames=o['support_frames'][::k], frame_every_saved=save_every,
                        frame_every_stats=frame_every, pieces=o['pieces'].astype(np.float64),
                        **{'extent_' + a: v for a, v in o['extent_series'].items()}, **extra)
    (out / (name + '.json')).write_text(json.dumps(rec, indent=1))
    return name, '%.0f s' % t_all


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--arms', nargs='+', default=['YA-original', 'YA-patched', 'MY-fixed'])
    ap.add_argument('--modes', nargs='+', default=['+', '-'])
    ap.add_argument('--start', type=int, default=0)
    ap.add_argument('--n', type=int, default=20)
    ap.add_argument('--steps', type=int, default=20000)
    ap.add_argument('--jobs', type=int, default=max(1, os.cpu_count() or 2))
    ap.add_argument('--out', default='results/v6_pilot')
    ap.add_argument('--save-trajectories', type=int, default=0,
                    help='keep full tip trajectories for the first k indices of the range')
    a = ap.parse_args(argv)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    tasks = [(arm, m, i, a.out, a.steps, i < a.start + a.save_trajectories)
             for i in range(a.start, a.start + a.n) for m in a.modes for arm in a.arms]
    if a.jobs == 1:
        for t in tasks:
            print(*_wrap(t), flush=True)
        return
    import multiprocessing as mp
    with mp.get_context('spawn').Pool(a.jobs, maxtasksperchild=1) as pool:
        for name, msg in pool.imap_unordered(_wrap, tasks, chunksize=1):
            print(name, msg, flush=True)


def _wrap(t):
    arm, m, i, out, steps, traj = t
    try:
        return run_task(arm, m, i, out, steps, save_trajectories=traj)
    except Exception as e:  # one failed task must not stop the bank
        return task_name(arm, m, i), 'FAILED %r' % e


if __name__ == '__main__':
    main()
