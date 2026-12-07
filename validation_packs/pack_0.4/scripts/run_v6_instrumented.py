from pathlib import Path
import json, numpy as np
from srvt_v3.my_fixed import run_my_fixed, rescaled_my_fixed_config
from srvt_v3.phenotypes import snapshot_metrics

out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
# Figure-4-like times: 126..1638 hours; dt physical =0.21 h -> multiples of 600 steps.
snaps=tuple(range(600,7801,600))
cfg=rescaled_my_fixed_config(512, steps=7800)
# Resolution helper preserves all frozen physical lengths while changing pixel size.
allrows=[]
for seed in (20261017,):
    r=run_my_fixed(cfg,seed=seed,snapshot_steps=snaps)
    for step,s in r['snapshots'].items():
        m=snapshot_metrics(s,r['fovea'],r['disc'],cfg.faz_radius_cells)
        m.update({'seed':seed,'step':step,'hours':step*0.21})
        allrows.append(m)
# Write CSV manually to avoid pandas dependency.
keys=sorted({k for row in allrows for k in row})
import csv
with open(out/'V6_instrumented_snapshots.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(allrows)
summary={
 'n_seeds':1,'n_snapshots_per_seed':len(snaps),
 'min_faz_occupancy':float(np.nanmin([r['faz_occupancy'] for r in allrows])),
 'max_temporal_corridor_score':float(np.nanmax([r['temporal_corridor_score'] for r in allrows])),
 'max_notch_index':float(np.nanmax([r['notch_index'] for r in allrows])),
 'status':'single-seed instrumented 512-grid developmental run in limited workspace; not formal V6 (requires frozen 1024-grid and published-realisation reference spread).'
}
(out/'V6_instrumented_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
