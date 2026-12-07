"""Joint (+ and -) power against runs per arm and mode, from the variance pilot (grayscale, 300 dpi)."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
A = json.load(open('results/v6_varpilot_analysis.json')); OUT = Path('results/figures'); OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
fig, a = plt.subplots(figsize=(3.4, 2.4))
for key, ls, lab in (('delta_0.00_SD', '-', '0 SD'), ('delta_0.05_SD', '--', '0.05 SD')):
    c = A['power'][key]['curve']
    a.plot([r['n'] for r in c], [r['joint'] for r in c], ls, color='0.1', marker='o', ms=3, lw=1, label=lab)
a.axhline(0.9, color='0.6', lw=0.8)
a.set_xlabel('runs per arm and mode'); a.set_ylabel('joint power'); a.set_ylim(0, 1.02)
a.legend(frameon=False, fontsize=7, loc='lower right')
fig.tight_layout()
for ext in ('png', 'tif'):
    fig.savefig(OUT / ('Fig_V6_joint_power.' + ext), dpi=300, **({'pil_kwargs': {'compression': 'tiff_lzw'}} if ext == 'tif' else {}))
print('ok')
