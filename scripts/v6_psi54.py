"""V6 sensitivity variant: branching offset psi in the paper's range +-54 deg instead of the code's
+-126 deg (spec Section 5, code-paper difference). MY-fixed, both modes, the 20 variance-pilot
seeds (indices 20-39), so each variant run is paired with the +-126 deg run of the same seed
(common random numbers). Reports paired mean differences in reference SD for the critical and
exploratory statistics. Usage: python scripts/v6_psi54.py [jobs]"""
import glob, json, os, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
OUT = Path('results/v6_psi54'); VAR = Path('results/v6_varpilot')


def job(args):
    mode, i = args
    from srvt.v6 import my_fixed, stats, pilot
    name = 'MY-psi54_%s_%03d' % ('plus' if mode == '+' else 'minus', i)
    if (OUT / (name + '.json')).exists():
        return name
    t = time.time()
    o = my_fixed.run(my_fixed.Fig5Config(psi_half_deg=54.0), mode, pilot.my_seed(mode, i), frame_every=100)
    s = stats.run_statistics(o)
    np.savez_compressed(OUT / (name + '.npz'), cells=o['cells'], pieces=o['pieces'])
    (OUT / (name + '.json')).write_text(json.dumps(dict(index=i, mode=mode, seconds=time.time() - t, psi_half_deg=54.0,
        bio_seed=pilot.my_seed(mode, i), statistics={k: (None if not np.isfinite(v) else float(v)) for k, v in s.items()}), indent=1))
    return name


def analyse():
    sys.argv = [sys.argv[0]]
    import importlib.util
    spec = importlib.util.spec_from_file_location('vpa', 'scripts/v6_varpilot_analysis.py')
    T = json.load(open('results/v6_template.json')); VA = json.load(open('results/v6_varpilot_analysis.json'))
    from srvt.v6 import stats as S
    res = {}
    for m in '+-':
        M = VA['modes'][m]; t = T[m]
        keys = M['critical'] + ['explore_retro_piece_fraction', 'explore_retro_max_run_cells', 'explore_retro_max_run_net_cells',
                                'explore_u_segment_fraction', 'branch_count', 'low_oxy_steps']
        keys = list(dict.fromkeys(keys))

        def derive(st, pieces):
            g = lambda k: np.nan if st.get(k) is None else st[k]
            dc = [S.axial_dev(g(c + '_angle'), v) for c, v in t['crop_axial_mean'].items()]
            ds = [g(s) - v for s, v in t['strip_mean'].items()]
            d = dict(G_orientation=np.nanmean(np.sin(dc) ** 2), V_verticality=np.nanmean(np.sin(ds) ** 2))
            d.update(S.retrograde_stats(pieces))
            v = g('tV_T150'); d['tV_T150'] = 20000 if not np.isfinite(v) else v
            return [d[k] if k in d else g(k) for k in keys]
        A, B = [], []
        for i in range(20, 40):
            mn = 'plus' if m == '+' else 'minus'
            a = json.load(open(OUT / ('MY-psi54_%s_%03d.json' % (mn, i))))['statistics']
            b = json.load(open(VAR / ('MY-fixed_%s_%03d.json' % (mn, i))))['statistics']
            A.append(derive(a, np.load(OUT / ('MY-psi54_%s_%03d.npz' % (mn, i)))['pieces']))
            B.append(derive(b, np.load(VAR / ('MY-fixed_%s_%03d.npz' % (mn, i)))['pieces']))
        A, B = np.array(A, float), np.array(B, float); D = A - B
        sd = np.nanstd(B, 0, ddof=1)
        res[m] = {k: dict(mean_126=float(np.nanmean(B[:, j])), mean_54=float(np.nanmean(A[:, j])),
                          paired_diff_sd=float(np.nanmean(D[:, j]) / sd[j]) if sd[j] > 0 else None,
                          ci90_sd=[float((np.nanmean(D[:, j]) + z * np.nanstd(D[:, j], ddof=1) / np.sqrt(20) * 1.729) / sd[j])
                                   for z in (-1, 1)] if sd[j] > 0 else None)
                  for j, k in enumerate(keys)}
    Path('results/v6_psi54_analysis.json').write_text(json.dumps(res, indent=1))
    for m, r in res.items():
        print('mode', m)
        for k, v in r.items():
            print('   %-34s 126: %10.4g  54: %10.4g  paired diff %s SD' % (k, v['mean_126'], v['mean_54'],
                  None if v['paired_diff_sd'] is None else round(v['paired_diff_sd'], 2)))


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    import multiprocessing as mp
    jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with mp.get_context('spawn').Pool(jobs, maxtasksperchild=1) as p:
        for n in p.imap_unordered(job, [(m, i) for i in range(20, 40) for m in '+-']):
            print(n, flush=True)
    analyse()
