from pathlib import Path
import json, numpy as np
from srvt_v3.surface_mesh import make_spherical_cap, vertex_adjacency
from srvt_v3.support_mesh import measure_raw_eden_factor, simulate_eden_front_fast

out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
rows=[]; ensembles={}
for edge in (.24,.16):
  mesh=make_spherical_cap(radius=8,cap_radius=4,edge=edge)
  # c estimate across 8 seeds
  for seed in range(5):
    r=measure_raw_eden_factor(mesh,dt=.02,rate=1.0,initial_radius=.35,steps=300,seed=seed+1)
    rows.append({'edge':edge,'seed':seed+1,'c_raw':r['c_raw'],'front_speed':r['front_speed'],
                 'mean_edge':r['mean_edge']})
  # Isotropy must test *mesh-induced* direction, not stochastic roughness within one run.
  # Average sector trajectories over independent seeds, then compare sector slopes.
  fronts=[]; times=None
  for seed in range(12):
    t,f=simulate_eden_front_fast(mesh,dt=.02,rate=1.0,initial_radius=.35,steps=260,seed=1000+seed)
    times=t; fronts.append(f)
  F=np.asarray(fronts)  # seed,time,sector
  meanF=np.nanmean(F,axis=0)
  slopes=[]
  for k in range(meanF.shape[1]):
    y=meanF[:,k]
    use=np.isfinite(y)&(y<0.75*mesh.cap_radius)&(times>times.min())
    slopes.append(np.polyfit(times[use],y[use],1)[0] if np.sum(use)>=3 else np.nan)
  slopes=np.asarray(slopes)
  sector_cv=float(np.nanstd(slopes)/np.nanmean(slopes))
  ensembles[str(edge)]={'n_seeds':12,'sector_speed_mean':float(np.nanmean(slopes)),
                        'sector_speed_cv':sector_cv,'sector_speeds':slopes.tolist()}
summary={'rows':rows,
         'mean_c_by_edge':{str(e):float(np.mean([x['c_raw'] for x in rows if x['edge']==e])) for e in (.24,.16)},
         'cv_c_by_edge':{str(e):float(np.std([x['c_raw'] for x in rows if x['edge']==e],ddof=1)/np.mean([x['c_raw'] for x in rows if x['edge']==e])) for e in (.24,.16)},
         'isotropy_ensemble':ensembles,
         'status':'pre-production mesh pre-check; formal V4 awaits V0 production growth mesh. Ensemble sector-speed CV isolates mesh-direction bias from stochastic front roughness.'}
(out/'V4_mesh_eden_precheck.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2))
