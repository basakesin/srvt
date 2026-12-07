"""Exploratory: where the long retrograde runs are. For each arm and mode, the variance-pilot run
with the longest retrograde run; final vessel mask in light grey, retrograde runs with path >= 20
cells in black (piece centroids), disc as an open circle. Grayscale, 300 dpi TIFF + PNG."""
import glob, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt.v6 import stats as S  # noqa: E402
VAR = Path('results/v6_varpilot'); OUT = Path('results/figures'); DISC = (256, 356)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
fig, ax = plt.subplots(2, 2, figsize=(4.6, 4.6)); info = {}
for r_, (mn, m) in enumerate((('plus', '+'), ('minus', '-'))):
    for c_, arm in enumerate(('YA-patched', 'MY-fixed')):
        best = None
        for f in sorted(glob.glob(str(VAR / ('%s_%s_*.npz' % (arm, mn))))):
            z = np.load(f); runs = S.retro_runs(z['pieces'], DISC)
            L = max((q['path_cells'] for q in runs), default=0)
            if best is None or L > best[0]:
                best = (L, f, runs)
        L, f, runs = best; z = np.load(f); P = z['pieces']
        img = np.ones((512, 512)); img[z['cells'] > 0] = 0.75
        a = ax[r_, c_]; a.imshow(img[6:506, 6:506], cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        long_ = [q for q in runs if q['path_cells'] >= 20]
        for q in long_:
            seg = P[q['first']:q['last'] + 1]
            pts = np.vstack([seg[0, 1:3] - 0.5 * seg[0, 3:5], seg[:, 1:3] + 0.5 * seg[:, 3:5]])
            a.plot(pts[:, 1] - 6, pts[:, 0] - 6, color='k', lw=1.1)
        a.plot(DISC[1] - 6, DISC[0] - 6, 'o', mfc='none', mec='k', ms=5, mew=0.8)
        a.set_xticks([]); a.set_yticks([])
        a.text(0.03, 0.97, 'abcd'[2 * r_ + c_], transform=a.transAxes, va='top', fontsize=9, fontweight='bold')
        info['%s %s' % (arm, m)] = dict(file=Path(f).name, longest_run_cells=L, runs_ge_20=len(long_),
                                        longest_net_cells=max(runs, key=lambda q: q['path_cells'])['net_towards_disc_cells'])
fig.subplots_adjust(0.01, 0.01, 0.99, 0.99, 0.03, 0.03)
for ext in ('png', 'tif'):
    fig.savefig(OUT / ('Fig_V6_retrograde.' + ext), dpi=300, **({'pil_kwargs': {'compression': 'tiff_lzw'}} if ext == 'tif' else {}))
Path('results/v6_retrograde_figure_runs.json').write_text(json.dumps(info, indent=1))
print(json.dumps(info, indent=1))
