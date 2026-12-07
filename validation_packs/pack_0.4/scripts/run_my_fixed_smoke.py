from __future__ import annotations
import json,sys,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from srvt_v3.my_fixed import MYFixedConfig,run_my_fixed


def main():
    # Structural smoke only. Published V6 remains L=1024, 20,000 steps.
    cfg=MYFixedConfig(L=512,steps=1000,support_mask_radius=240.0)
    t=time.time(); r=run_my_fixed(cfg,seed=20261017,snapshot_steps=(250,500,1000)); elapsed=time.time()-t
    fov=r['fovea']; yy,xx=np.indices(r['cells'].shape)
    dist=np.sqrt((xx-fov[1])**2+(yy-fov[0])**2)
    faz10=r['support'][dist<cfg.faz_radius_cells].mean()
    payload={
      'L':cfg.L,'steps':cfg.steps,'elapsed_s':elapsed,'seed':r['seed'],
      'vessel_pixels':int(r['cells'].sum()),'support_pixels':int(r['support'].sum()),
      'n_tips_final':int(len(r['tips'])),'branch_count':int(r['branch_count']),
      'support_fraction_inside_faz_radius':float(faz10),
      'finite_oxygen':bool(np.isfinite(r['oxygen']).all()),
      'status':'SMOKE_PASS' if np.isfinite(r['oxygen']).all() and faz10==0 and r['cells'].sum()>cfg.n_initial_tips else 'SMOKE_FAIL',
      'note':'Not V6. V6 requires the frozen 1024^2/20,000-step setup and six phenotypes.'
    }
    (ROOT/'results'/'V6_my_fixed_smoke.json').write_text(json.dumps(payload,indent=2))
    # Save compact final masks for later plotting/debugging, not full oxygen/snapshots.
    np.savez_compressed(ROOT/'results'/'V6_my_fixed_smoke_masks.npz',cells=r['cells'],support=r['support'],tips=r['tips'])
    print(json.dumps(payload,indent=2))
if __name__=='__main__': main()
