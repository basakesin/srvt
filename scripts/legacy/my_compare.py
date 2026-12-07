"""Run the pack's clean-room MY-fixed (srvt_v3.my_fixed) at the 512 rescaled setting used for its montage and
at the canonical 1024 setting, same seed, snapshots at 252/630/1008/1386/1638 h. Records support extent,
tips, branching and vessel length; saves masks for a comparison figure."""
import sys, time, json
import numpy as np
sys.path.insert(0, '/home/claude/ext/pack04/SRVT_v3_validation_pack_0.4')
from srvt_v3.my_fixed import run_my_fixed, rescaled_my_fixed_config, MYFixedConfig
OUT = '/home/claude/outputs/pack_review'
import os; os.makedirs(OUT, exist_ok=True)
SNAPS = (1200, 3000, 4800, 6600, 7800)
res = {}
for name, cfg in [('L512_rescaled', rescaled_my_fixed_config(512, steps=7800)), ('L1024_canonical', MYFixedConfig(steps=7800))]:
    t0 = time.time()
    r = run_my_fixed(cfg, seed=20261017, snapshot_steps=SNAPS)
    mm_per_cell = cfg.dx * 4.38     # 1 model length = 10 canonical cells = 0.438 mm
    disc = r['disc']; L = cfg.L
    rows = []; masks = {}
    yy, xx = np.indices((L, L))
    for s in SNAPS:
        snap = r['snapshots'][s]
        sup = snap['support']; cells = snap['cells']
        dxp = xx - disc[1]                                         # +x = away from the fovea
        east = sup & (np.abs(yy - disc[0]) < 3) & (dxp > 0)
        r_east = (dxp[east].max() * mm_per_cell) if east.any() else 0.0
        rows.append(dict(hours=s * 0.21, support_area_mm2=float(sup.sum() * mm_per_cell ** 2),
                         support_east_extent_mm=float(r_east), tips=int(len(snap['tips'])),
                         vessel_cells=int(cells.sum()), vessel_length_mm_approx=float(cells.sum() * mm_per_cell)))
        masks['support_%d' % s] = sup; masks['cells_%d' % s] = cells
    np.savez_compressed(OUT + '/%s_masks.npz' % name, fovea=r['fovea'], disc=r['disc'], **masks)
    res[name] = dict(L=L, mm_per_cell=mm_per_cell, branch_count_total=int(r['branch_count']), seconds=time.time() - t0, snapshots=rows)
    print(name, json.dumps(res[name], indent=1), flush=True)
json.dump(res, open(OUT + '/my_fixed_512_vs_1024.json', 'w'), indent=1)
