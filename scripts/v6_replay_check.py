"""V6 supplement: (1) full-length replays of pilot seeds must equal the YA-patched pilot masks;
(2) replays with new seeds sample the shipped mechanics cheaply (for sampling checks).
Usage: python scripts/v6_replay_check.py results/v6_replay"""
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)


def job(args):
    seq, mode = args
    from srvt.v6 import replay, stats
    t = time.time(); o = replay.run(seq, mode); s = stats.run_statistics(o)
    name = 'replay_%s_%03d' % ('plus' if mode == '+' else 'minus', seq)
    np.save(OUT / (name + '_cells.npy'), o['cells'])
    (OUT / (name + '.json')).write_text(json.dumps(dict(seq=seq, mode=mode, seconds=time.time() - t,
        statistics={k: (None if not np.isfinite(v) else float(v)) for k, v in s.items()}), indent=1))
    return name


if __name__ == '__main__':
    tasks = [(i, m) for i in range(5) for m in '+-'] + [(i, '+') for i in range(20, 40)]
    with mp.get_context('spawn').Pool(2, maxtasksperchild=1) as p:
        for n in p.imap_unordered(job, tasks):
            print(n, flush=True)
