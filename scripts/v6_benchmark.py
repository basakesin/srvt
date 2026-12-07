"""Worker benchmark for the laptop: throughput (runs/hour) and peak RAM for J parallel workers.
Each worker runs one full YA-patched and one full MY-fixed run (20,000 steps), so the peak RAM is real;
about 25 minutes for 4, 6, 8 and 10 workers. Usage: python scripts/v6_benchmark.py 4 6 8 10"""
import json, os, sys, time, tempfile, threading
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import psutil  # noqa: E402

STEPS = 20000


def task(args):
    arm, i, out = args
    from srvt.v6.pilot import run_task
    t = time.time(); run_task(arm, '+', i, out, steps=STEPS)
    return arm, time.time() - t


def peak_watch(stop, box):
    me = psutil.Process()
    while not stop.is_set():
        try:
            rss = me.memory_info().rss + sum(c.memory_info().rss for c in me.children(recursive=True))
            box[0] = max(box[0], rss)
        except psutil.Error:
            pass
        time.sleep(0.5)


if __name__ == '__main__':
    import multiprocessing as mp
    res = {}
    for J in map(int, sys.argv[1:] or ['4', '6', '8', '10']):
        out = tempfile.mkdtemp(); tasks = [(a, 1000 + k, out) for k in range(J) for a in ('YA-patched', 'MY-fixed')]
        box = [0]; stop = threading.Event(); th = threading.Thread(target=peak_watch, args=(stop, box)); th.start()
        t0 = time.time()
        with mp.get_context('spawn').Pool(J, maxtasksperchild=1) as p:
            times = p.map(task, tasks, chunksize=1)
        wall = time.time() - t0; stop.set(); th.join()
        per = {a: sum(t for b, t in times if b == a) / J * 20000 / STEPS for a in ('YA-patched', 'MY-fixed')}
        res[J] = dict(wall_s=wall, runs_per_hour_full_length=2 * J * 3600 / (wall * 20000 / STEPS),
                      seconds_per_full_run=per, peak_ram_GB=box[0] / 1e9)
        print(J, 'workers:', json.dumps(res[J]), flush=True)
    Path('results').mkdir(exist_ok=True)
    Path('results/benchmark_windows.json').write_text(json.dumps(res, indent=1))
