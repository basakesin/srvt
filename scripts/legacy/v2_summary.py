"""Summarise V2_multi*.json: Bi_c per mesh size and representation (mean over realisations), the spread
against the criterion (+-15% of the overall mean), and R(Pi) curve agreement between mesh sizes."""
import glob, json
import numpy as np
from common import OUT, crossing

runs = {}
for fn in sorted(glob.glob(OUT + '/V2_multi*.json')):
    d = json.load(open(fn))
    PIS = np.array(d['Pi'])
    for k, v in d.items():
        if k.startswith('h='):
            runs[k] = v
groups = {}
for k, v in runs.items():
    h = k.split(',')[0]; rs = k.split(',')[2]
    groups.setdefault((h, rs), []).append(v)
print('%-10s %-9s %-26s %-8s %s' % ('mesh', 'r_s', 'Bi_c per realisation', 'Bi_c(R)', 'flat-tip CV'))
allbic = {}
for (h, rs), vs in sorted(groups.items()):
    Rm = np.mean([np.array(v['R']) for v in vs], axis=0)          # realisation-averaged curve
    bic_mean_curve = crossing(PIS, Rm) * vs[0]['delta_V'] / 2
    allbic[(h, rs)] = bic_mean_curve
    cv = np.mean([np.mean(v['cv_flat']) for v in vs])
    print('%-10s %-9s %-26s %-8.2f %.3f' % (h, rs, ', '.join('%.2f' % v['Bi_c'] for v in vs), bic_mean_curve, cv))
vals = np.array(list(allbic.values()))
print('Bi_c of realisation-averaged curves: mean %.2f, max deviation %.1f%% (criterion 15%%)' % (vals.mean(), 100 * np.max(np.abs(vals / vals.mean() - 1))))
# curve agreement between mesh sizes, same representation
for rs in sorted({k[1] for k in groups}):
    hs = sorted({k[0] for k in groups if k[1] == rs}, key=lambda s: -float(s.split('=')[1]))
    curves = {h: np.mean([np.array(v['R']) for v in groups[(h, rs)]], axis=0) for h in hs}
    ref = hs[-1]
    for h in hs[:-1]:
        print('%s: max |R(%s) - R(%s)| = %.4f' % (rs, h, ref, np.max(np.abs(curves[h] - curves[ref]))))
