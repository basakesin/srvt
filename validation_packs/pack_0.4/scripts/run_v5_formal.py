from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import kstest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from srvt_v3.circular import sample_von_mises_increment
from srvt_v3.geometry import sphere_exp,tangent_step_then_project


def main():
    rng=np.random.default_rng(20261017)
    n=10_000; steps=1000
    alpha_mm_day=0.325
    dt=0.21/24.0
    step_len=alpha_mm_day*dt
    pos=np.zeros((n,2),float)
    for _ in range(steps):
        th=sample_von_mises_increment(rng,0.0,size=n)
        pos[:,0]+=step_len*np.cos(th); pos[:,1]+=step_len*np.sin(th)
    mean=pos.mean(axis=0)
    se=pos.std(axis=0,ddof=1)/np.sqrt(n)
    z=np.abs(mean/se)

    th=sample_von_mises_increment(rng,0.0,size=100_000)
    u=(th%(2*np.pi))/(2*np.pi)
    ks=kstest(u,'uniform')

    radius=8.0; x=np.array([0.,0.,radius])
    geom={}
    for s in (0.05,0.10,0.20,0.40):
        d=np.array([s,0.,0.])
        err=np.linalg.norm(sphere_exp(x,d,radius)-tangent_step_then_project(x,d,radius))
        geom[str(s)]=float(err)
    payload={
      'n_tips':n,'n_steps':steps,'step_len_mm':step_len,
      'mean_displacement_mm':mean.tolist(),'SE_mm':se.tolist(),'abs_z':z.tolist(),
      'mean_displacement_within_3SE':bool(np.all(z<3)),
      'kappa0_uniform_KS_D':float(ks.statistic),'kappa0_uniform_KS_p':float(ks.pvalue),
      'projection_errors_mm':geom,'projection_all_below_1e-3':bool(max(geom.values())<1e-3),
      'status':'PASS' if np.all(z<3) and max(geom.values())<1e-3 else 'FAIL',
      'note':'KS is descriptive support for the frozen iid-uniform equivalence; the frozen numeric gates are zero-drift within 3 SE and projection error <1e-3 mm.'
    }
    (ROOT/'results'/'V5_random_geometry.json').write_text(json.dumps(payload,indent=2))
    print(json.dumps(payload,indent=2))
if __name__=='__main__': main()
