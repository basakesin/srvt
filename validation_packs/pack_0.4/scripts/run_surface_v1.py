from pathlib import Path
import json, numpy as np
from srvt_v3.surface_mesh import make_spherical_cap, edge_lengths
from srvt_v3.fem_surface import assemble_p1, solve_phi_surface, solve_w_surface, solve_absorber_surface, vertex_gradients

out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
rows=[]
for edge in (0.24,0.12):
    mesh=make_spherical_cap(radius=8.0,cap_radius=4.0,edge=edge)
    mats=assemble_p1(mesh)
    # radial vessel track on +x direction, width deliberately resolved on both meshes
    u,v=mesh.uv[:,0],mesh.uv[:,1]
    c=((np.abs(v)<=0.12)&(u<=1.5)&(u>=-2.5)).astype(float)
    phi=solve_phi_surface(mesh,c,.6,30,mats=mats)
    w=solve_w_surface(mesh,c,.6,30,mats=mats)
    identity=float(np.max(np.abs(phi-(1-w))))
    p0=solve_phi_surface(mesh,c,.6,0,mats=mats)
    plo=solve_phi_surface(mesh,c,.6,1e-3,mats=mats)
    additive=float(np.max(np.abs(plo-p0)))
    phi_hi=solve_phi_surface(mesh,c,.6,1e4,mats=mats)
    pref=solve_absorber_surface(mesh,c>0.5,.6,mats=mats)
    # Compare tissue only; vessel nodes are forced to zero in the reference.
    absorber=float(np.max(np.abs(phi_hi[~(c>0.5)]-pref[~(c>0.5)])))
    # Boundary-sensitivity descriptor: gradient magnitudes in an interior front/probe annulus.
    neu=solve_phi_surface(mesh,c,.6,30,mats=mats)
    diri=solve_phi_surface(mesh,c,.6,30,mats=mats,outer_dirichlet=1.0)
    gn=np.linalg.norm(vertex_gradients(mesh,neu),axis=1)
    gd=np.linalg.norm(vertex_gradients(mesh,diri),axis=1)
    probe=(u>1.55)&(u<2.1)&(np.abs(v)<.8)
    mn=float(np.mean(gn[probe])); md=float(np.mean(gd[probe]))
    pooled=float(np.sqrt((np.var(gn[probe],ddof=1)+np.var(gd[probe],ddof=1))/2))
    smd=float((md-mn)/pooled) if pooled>0 else 0.0
    el=edge_lengths(mesh)
    rows.append({'edge_target':edge,'n_vertices':len(mesh.xyz),'n_triangles':len(mesh.tri),
                 'mean_edge':float(el.mean()),'identity_max_abs':identity,
                 'additive_max_abs':additive,'absorber_max_abs_tissue':absorber,
                 'boundary_gradient_smd':smd})
res={'rows':rows,'notes':'Synthetic spherical-cap P1 verification; formal V1 boundary statistic remains tied to production geometry.'}
(out/'V1_surface_fem.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
