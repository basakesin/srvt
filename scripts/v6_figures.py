"""V6 pilot figures (grayscale, 300 dpi TIFF + PNG, minimal text).
Fig. 1: final vessel masks, rows astrocyte mode (+, -), columns YA-original, YA-patched, MY-fixed
        (first pilot index); support region light grey. Fig. 2: joint power against runs per arm.
Usage: python scripts/v6_figures.py results/v6_pilot results/v6_pilot_analysis.json results/figures"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

PD, AJ, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
arms = ['YA-original', 'YA-patched', 'MY-fixed']; modes = [('plus', '+'), ('minus', '-')]


def save(fig, name):
    fig.savefig(OUT / (name + '.png'), dpi=300)
    fig.savefig(OUT / (name + '.tif'), dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


fig, ax = plt.subplots(2, 3, figsize=(6.0, 4.1))
for r, (mn, _) in enumerate(modes):
    for c, arm in enumerate(arms):
        z = np.load(PD / ('%s_%s_000.npz' % (arm, mn)))
        cells, sup = z['cells'], z['support_frames'][-1]
        img = np.ones(cells.shape); img[sup > 0] = 0.85; img[cells > 0] = 0.0
        a = ax[r, c]; a.imshow(img[6:506, 6:506], cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        a.set_xticks([]); a.set_yticks([])
        a.text(0.03, 0.97, 'abcdef'[3 * r + c], transform=a.transAxes, va='top', ha='left', fontsize=9, fontweight='bold')
fig.subplots_adjust(0.01, 0.01, 0.99, 0.99, 0.03, 0.03)
save(fig, 'Fig_V6_masks')

A = json.load(open(AJ))
fig, a = plt.subplots(figsize=(3.4, 2.4))
for (mode, M), ls in zip(A['modes'].items(), ['-', '--']):
    cur = np.array(M['power']['delta_0.00_SD']['curve'])
    a.plot(cur[:, 0], cur[:, 1], ls, color='0.1', marker='o', ms=3, lw=1, label='(%s)' % mode)
a.axhline(0.9, color='0.6', lw=0.8)
a.set_xlabel('runs per arm'); a.set_ylabel('joint power'); a.set_ylim(0, 1.02)
a.legend(frameon=False, fontsize=7)
fig.tight_layout()
save(fig, 'Fig_V6_power')
print('figures written to', OUT)
