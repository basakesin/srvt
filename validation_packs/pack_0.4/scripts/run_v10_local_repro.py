from pathlib import Path
import json, hashlib, numpy as np
from srvt_v3.my_fixed import MYFixedConfig,run_my_fixed

out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
cfg=MYFixedConfig(L=512,steps=1000)
r1=run_my_fixed(cfg,seed=20261017); r2=run_my_fixed(cfg,seed=20261017)
def sha(a): return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
res={
 'same_cells':bool(np.array_equal(r1['cells'],r2['cells'])),
 'same_support':bool(np.array_equal(r1['support'],r2['support'])),
 'same_tips':bool(np.array_equal(r1['tips'],r2['tips'])),
 'cell_sha256':sha(r1['cells']), 'support_sha256':sha(r1['support']), 'tips_sha256':sha(r1['tips']),
 'branch_count':int(r1['branch_count']), 'n_tips':int(len(r1['tips'])),
 'status':'LOCAL_PASS' if (np.array_equal(r1['cells'],r2['cells']) and np.array_equal(r1['support'],r2['support']) and np.array_equal(r1['tips'],r2['tips'])) else 'FAIL',
 'note':'Formal V10 remains pending until the same frozen run is compared on Windows and Linux.'
}
(out/'V10_local_repro.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
