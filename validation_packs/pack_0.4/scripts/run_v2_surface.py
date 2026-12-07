from pathlib import Path
import csv,json,numpy as np
from srvt_v3.surface_mesh import make_spherical_cap_sunflower,edge_lengths
from srvt_v3.canonical_surface import crossover_surface
out=Path(__file__).resolve().parents[1]/'results'; out.mkdir(exist_ok=True)
ell=.5; bis=np.logspace(np.log10(.25),np.log10(8),13)
rows=[]
for edge in (.10,.07):
 mesh=make_spherical_cap_sunflower(radius=8,cap_radius=2.5,edge=edge)
 for rep in ('strip','gaussian'):
  for dv in (.10,.20,.40):
   bc,rat=crossover_surface(mesh,ell_d=ell,delta_v=dv,representation=rep,bis=bis)
   rows.append({'edge_target':edge,'mean_edge':float(edge_lengths(mesh).mean()),'n_vertices':len(mesh.xyz),
                'representation':rep,'delta_v':dv,'bi_c':bc,
                'r_min':float(np.nanmin(rat)),'r_max':float(np.nanmax(rat))})
with open(out/'V2_surface_crossovers.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
vals=np.array([r['bi_c'] for r in rows if r['bi_c'] is not None],float); med=float(np.median(vals))
res={'n_conditions':len(rows),'bi_c_min':float(vals.min()),'bi_c_max':float(vals.max()),'bi_c_median':med,
     'max_relative_deviation_from_median':float(np.max(np.abs(vals-med))/med),
     'full_range_over_median':float((vals.max()-vals.min())/med),
     'criterion':'Bi_c within +/-15% across two mesh sizes and two vessel representations; this is spherical pre-production geometry.',
     'rows':rows}
(out/'V2_surface_summary.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='rows'},indent=2))
