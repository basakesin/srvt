"""Eden support-front utilities on triangular meshes (V4 instrumentation)."""
from __future__ import annotations
import numpy as np
from .surface_mesh import SurfaceMesh, vertex_adjacency


def eden_mesh_step(occupied: np.ndarray, adjacency: list[np.ndarray], p: np.ndarray,
                   rng: np.random.Generator, allowed: np.ndarray | None=None) -> np.ndarray:
    occ=np.asarray(occupied,bool).copy(); p=np.asarray(p,float)
    if allowed is None: allowed=np.ones_like(occ,bool)
    frontier=[]
    for i in np.flatnonzero(~occ & allowed & (p>0)):
        if np.any(occ[adjacency[i]]): frontier.append(i)
    if frontier:
        ids=np.asarray(frontier,int)
        take=rng.random(len(ids)) < p[ids]
        occ[ids[take]]=True
    return occ


def radial_front_radius(mesh: SurfaceMesh, occupied: np.ndarray, n_sector: int=36,
                        q: float=0.95) -> np.ndarray:
    uv=mesh.uv; r=np.linalg.norm(uv,axis=1); ang=np.mod(np.arctan2(uv[:,1],uv[:,0]),2*np.pi)
    out=np.full(n_sector,np.nan)
    for k in range(n_sector):
        lo=2*np.pi*k/n_sector; hi=2*np.pi*(k+1)/n_sector
        m=occupied & (ang>=lo) & (ang<hi)
        if np.any(m): out[k]=np.quantile(r[m],q)
    return out


def measure_raw_eden_factor(mesh: SurfaceMesh, *, dt: float=0.01, rate: float=1.0,
                            initial_radius: float=0.35, steps: int=300, seed: int=1):
    """Measure c = v_front/(rate * mean_edge) on a static mesh with inhibitor off."""
    adj=vertex_adjacency(mesh); uv=mesh.uv; rr=np.linalg.norm(uv,axis=1)
    occ=rr<=initial_radius
    # Local mean edge length for the frozen rate expression.
    le=np.empty(len(adj),float)
    for i,nb in enumerate(adj):
        le[i]=np.mean(np.linalg.norm(mesh.xyz[nb]-mesh.xyz[i],axis=1)) if len(nb) else np.nan
    mean_edge=float(np.nanmean(le))
    p=np.full(len(occ),1-np.exp(-rate*dt))
    rng=np.random.default_rng(seed)
    times=[]; med=[]; cv=[]
    for s in range(steps):
        occ=eden_mesh_step(occ,adj,p,rng)
        if (s+1)%20==0:
            fr=radial_front_radius(mesh,occ,n_sector=36,q=.95)
            finite=np.isfinite(fr)
            times.append((s+1)*dt); med.append(np.nanmedian(fr)); cv.append(np.nanstd(fr[finite])/np.nanmean(fr[finite]))
    times=np.asarray(times); med=np.asarray(med)
    # Fit after initial transient but before boundary influence.
    use=(med < 0.75*mesh.cap_radius) & (times>times.min())
    if np.sum(use)<3: use=np.isfinite(med)
    slope=float(np.polyfit(times[use],med[use],1)[0])
    c=slope/(rate*mean_edge)
    return {'c_raw':c,'front_speed':slope,'mean_edge':mean_edge,
            'sector_cv_median':float(np.nanmedian(np.asarray(cv)[use])),
            'times':times,'median_front':med,'sector_cv':np.asarray(cv)}


def simulate_eden_front(mesh: SurfaceMesh, *, dt: float=0.02, rate: float=1.0,
                        initial_radius: float=0.35, steps: int=300, seed: int=1,
                        sample_every: int=20, n_sector: int=36):
    """Return time x sector front radii for mesh-isotropy ensemble checks."""
    adj=vertex_adjacency(mesh); rr=np.linalg.norm(mesh.uv,axis=1)
    occ=rr<=initial_radius
    p=np.full(len(occ),1-np.exp(-rate*dt))
    rng=np.random.default_rng(seed)
    times=[]; fronts=[]
    for s in range(steps):
        occ=eden_mesh_step(occ,adj,p,rng)
        if (s+1)%sample_every==0:
            times.append((s+1)*dt)
            fronts.append(radial_front_radius(mesh,occ,n_sector=n_sector,q=.95))
    return np.asarray(times),np.asarray(fronts)


def eden_mesh_step_sparse(occupied: np.ndarray, adjacency_csr, p: np.ndarray,
                          rng: np.random.Generator, allowed: np.ndarray | None=None) -> np.ndarray:
    occ=np.asarray(occupied,bool).copy(); p=np.asarray(p,float)
    if allowed is None: allowed=np.ones_like(occ,bool)
    has=(adjacency_csr @ occ.astype(np.int8))>0
    cand=(~occ)&allowed&(p>0)&has
    ids=np.flatnonzero(cand)
    if ids.size:
        take=rng.random(ids.size)<p[ids]
        occ[ids[take]]=True
    return occ


def simulate_eden_front_fast(mesh: SurfaceMesh, *, dt: float=0.02, rate: float=1.0,
                             initial_radius: float=0.35, steps: int=300, seed: int=1,
                             sample_every: int=20, n_sector: int=36):
    from .surface_mesh import adjacency_matrix
    A=adjacency_matrix(mesh); rr=np.linalg.norm(mesh.uv,axis=1)
    occ=rr<=initial_radius; p=np.full(len(occ),1-np.exp(-rate*dt)); rng=np.random.default_rng(seed)
    times=[]; fronts=[]
    for s in range(steps):
        occ=eden_mesh_step_sparse(occ,A,p,rng)
        if (s+1)%sample_every==0:
            times.append((s+1)*dt); fronts.append(radial_front_radius(mesh,occ,n_sector=n_sector,q=.95))
    return np.asarray(times),np.asarray(fronts)
