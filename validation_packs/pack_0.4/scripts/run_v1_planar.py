from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from srvt_v3.field_planar import solve_phi,solve_w,solve_w0,solve_dirichlet_absorber


def main():
    n=81; h=0.05; ell=0.5
    c=np.zeros((n,n),float)
    c[:,n//2-1:n//2+2]=1.0
    identities={}
    for pi in (0.01,30.0,3000.0):
        ph=solve_phi(c,ell,pi,h); w=solve_w(c,ell,pi,h)
        identities[str(pi)]=float(np.max(np.abs(ph-(1-w))))
    w_add=solve_w(c,ell,1e-3,h); w0=solve_w0(c,ell,h)
    add=float(np.max(np.abs(w_add-w0)))
    ph_abs=solve_phi(c,ell,1e4,h); ph_dir=solve_dirichlet_absorber(c,ell,h)
    absorb=float(np.max(np.abs(ph_abs-ph_dir)))
    payload={
      'identity_max_abs':identities,
      'identity_pass':bool(max(identities.values())<1e-10),
      'additive_limit_max_abs':add,'absorber_limit_max_abs':absorb,
      'limit_pass':bool(add<0.01 and absorb<0.01),
      'status':'PLANAR_LIMITS_PASS_SPHERICAL_PENDING' if max(identities.values())<1e-10 and add<0.01 and absorb<0.01 else 'PLANAR_FAIL',
      'pending':'Spherical P1-FEM and ora boundary-sensitivity arm required for formal V1 PASS.'
    }
    (ROOT/'results'/'V1_field_limits_planar.json').write_text(json.dumps(payload,indent=2))
    print(json.dumps(payload,indent=2))
if __name__=='__main__': main()
