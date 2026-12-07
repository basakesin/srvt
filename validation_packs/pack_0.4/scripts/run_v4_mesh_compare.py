from pathlib import Path
import json, numpy as np
from srvt_v3.surface_mesh import make_spherical_cap, make_spherical_cap_sunflower, edge_lengths
from srvt_v3.support_mesh import simulate_eden_front_fast

out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
res=[]
for method,maker in [('hex',make_spherical_cap),('sunflower',make_spherical_cap_sunflower)]:
  for edge in (.24,.16,.12):
    mesh=maker(radius=8,cap_radius=4,edge=edge)
    fronts=[]; times=None
    for seed in range(16):
      t,f=simulate_eden_front_fast(mesh,dt=.02,rate=1.0,initial_radius=.35,steps=260,seed=2000+seed)
      times=t; fronts.append(f)
    F=np.asarray(fronts)
    with np.errstate(invalid='ignore'):
      meanF=np.nanmean(F,axis=0)
    slopes=[]
    for k in range(meanF.shape[1]):
      y=meanF[:,k]; use=np.isfinite(y)&(y<0.75*mesh.cap_radius)&(times>times.min())
      slopes.append(np.polyfit(times[use],y[use],1)[0] if np.sum(use)>=3 else np.nan)
    slopes=np.asarray(slopes)
    res.append({'method':method,'edge_target':edge,'n_vertices':len(mesh.xyz),
                'mean_edge':float(edge_lengths(mesh).mean()),'n_seeds':16,
                'sector_speed_cv':float(np.nanstd(slopes)/np.nanmean(slopes)),
                'sector_speed_min':float(np.nanmin(slopes)),'sector_speed_max':float(np.nanmax(slopes))})
summary={'rows':res,'criterion':'sector-speed CV < 0.05 with inhibitor off; comparison is implementation selection, not a model change.'}
(out/'V4_mesh_compare.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
