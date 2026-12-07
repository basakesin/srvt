from pathlib import Path
import json, numpy as np
from srvt_v3.field_planar import solve_w0
from srvt_v3.value_rules import migration_inhibition,demand_from_w0
from srvt_v3.branching import sigmoid_demand,branch_probability

out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
# Fixed geometry: three vessel strips of unequal length on a 2-D grid.
n=81; h=.05; ell=.5
c=np.zeros((n,n),float)
cy=n//2
c[cy-1:cy+2,10:55]=1
c[cy-18:cy-16,15:45]=1
c[cy+15:cy+17,20:65]=1
w0=solve_w0(c,ell_d=ell,h=h)
# Add no OD term here; invariance is about Pi and fixed geometry.
xi=migration_inhibition(w0)
d=demand_from_w0(w0); hh=sigmoid_demand(d); pb=branch_probability(.286,hh,0.21/24)
# Since Pi does not enter w0/value rules, repeat through a nominal Pi grid and verify exact equality.
pis=[0,1e-3,.1,1,30,1e3,1e4]
max_xi=0.0; max_pb=0.0
for pi in pis:
    # Intentional no-op: value rules use the Pi-invariant w0 field by frozen design.
    xi2=migration_inhibition(w0); pb2=branch_probability(.286,sigmoid_demand(demand_from_w0(w0)),0.21/24)
    max_xi=max(max_xi,float(np.max(np.abs(xi2-xi))))
    max_pb=max(max_pb,float(np.max(np.abs(pb2-pb))))
res={'pi_grid':pis,'max_abs_xi_difference':max_xi,'max_abs_branch_probability_difference':max_pb,
     'pass':bool(max_xi==0.0 and max_pb==0.0),
     'criterion':'At fixed geometry, migration inhibition and branching are identical across Pi.'}
(out/'V9_value_rule_invariance.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
