"""Canonical flat-front verification embedded on a spherical P1 surface mesh.

This is the spherical companion to canonical_front.py for V2/V3 pre-checks. The
front is defined in retained tangent/material coordinates and solved on the mapped
spherical surface, so curvature and the P1 Laplace--Beltrami operator are active.
"""
from __future__ import annotations
import numpy as np
from scipy.special import erf
from scipy.interpolate import LinearNDInterpolator

from .surface_mesh import SurfaceMesh, edge_lengths
from .fem_surface import assemble_p1,solve_phi_surface,vertex_gradients
from .field_planar import exchange_pi_from_bi
from .canonical_front import find_crossover_bi


def track_centres(cap_radius: float, spacing: float) -> np.ndarray:
    lim=0.65*cap_radius
    k=int(np.floor(lim/spacing))
    return spacing*np.arange(-k,k+1,dtype=float)


def vessel_fraction_surface(mesh: SurfaceMesh, *, spacing: float, w_eff: float,
                            representation: str='strip', protrusion: float=0.0,
                            gaussian_sigma: float | None=None):
    u=mesh.uv[:,0]; v=mesh.uv[:,1]
    h=float(np.median(edge_lengths(mesh)))
    centres=track_centres(mesh.cap_radius,spacing)
    tips=np.zeros_like(centres); tips[np.argmin(abs(centres))]=protrusion
    c=np.zeros(len(u),float)
    ulo=u-h/2; uhi=u+h/2; vlo=v-h/2; vhi=v+h/2
    for yc,tip in zip(centres,tips):
        fx=np.clip((tip-ulo)/h,0,1)
        if representation=='strip':
            lo=yc-w_eff/2; hi=yc+w_eff/2
            fy=np.maximum(0,np.minimum(vhi,hi)-np.maximum(vlo,lo))/h
        elif representation=='gaussian':
            sig=gaussian_sigma if gaussian_sigma is not None else .6*w_eff
            zhi=(vhi-yc)/(np.sqrt(2)*sig); zlo=(vlo-yc)/(np.sqrt(2)*sig)
            fy=.5*w_eff*(erf(zhi)-erf(zlo))/h
        else: raise ValueError(representation)
        c+=fx*fy
    return np.clip(c,0,1),centres,tips


def sample_probe_gradient(mesh: SurfaceMesh, phi: np.ndarray, centres: np.ndarray,
                          tips: np.ndarray, probe: float) -> np.ndarray:
    gm=np.linalg.norm(vertex_gradients(mesh,phi),axis=1)
    interp=LinearNDInterpolator(mesh.uv,gm,fill_value=np.nan)
    pts=np.column_stack((tips+probe,centres))
    return np.asarray(interp(pts),float)



def effective_width_surface(mesh: SurfaceMesh, c_v: np.ndarray, *, spacing: float, x_sample: float) -> float:
    """Numerically evaluate w_eff = integral c_V dn for the central track.

    The integral is taken across one inter-track cell at a point safely behind the
    front. This makes Bi depend on the *represented* support width, as frozen in
    the specification, rather than on a nominal width that an irregular mesh may
    not preserve exactly.
    """
    interp=LinearNDInterpolator(mesh.uv,np.asarray(c_v,float),fill_value=np.nan)
    vv=np.linspace(-0.5*spacing,0.5*spacing,401)
    pts=np.column_stack((np.full_like(vv,x_sample),vv))
    z=np.asarray(interp(pts),float)
    ok=np.isfinite(z)
    if ok.sum()<10:
        raise RuntimeError('effective-width integration left mesh domain')
    return float(np.trapz(z[ok],vv[ok]))

def stability_ratio_surface(mesh: SurfaceMesh, *, bi: float, ell_d: float,
                            delta_v: float, spacing_ratio: float=.5,
                            probe_ratio: float=.2, protrusion_ratio: float=.25,
                            representation: str='strip', mats=None) -> float:
    if mats is None: mats=assemble_p1(mesh)
    w_eff=delta_v*ell_d; spacing=spacing_ratio*ell_d
    c,centres,tips=vessel_fraction_surface(mesh,spacing=spacing,w_eff=w_eff,
        representation=representation,protrusion=protrusion_ratio*ell_d)
    w_actual=effective_width_surface(mesh,c,spacing=spacing,x_sample=-0.75*ell_d)
    delta_actual=w_actual/ell_d
    pi=exchange_pi_from_bi(bi,delta_actual)
    phi=solve_phi_surface(mesh,c,ell_d,pi,mats=mats)
    g=sample_probe_gradient(mesh,phi,centres,tips,probe_ratio*ell_d)
    ic=int(np.argmin(abs(centres))); mask=np.isfinite(g); mask[ic]=False
    # discard outer tracks where cap boundary could matter
    if len(g)>4: mask[[0,-1]]=False
    base=float(np.nanmedian(g[mask]))
    return float(g[ic]/base)


def crossover_surface(mesh: SurfaceMesh, *, ell_d: float, delta_v: float,
                      representation: str, bis: np.ndarray) -> tuple[float|None,np.ndarray]:
    mats=assemble_p1(mesh)
    rr=np.array([stability_ratio_surface(mesh,bi=float(b),ell_d=ell_d,delta_v=delta_v,
                      representation=representation,mats=mats) for b in bis])
    return find_crossover_bi(bis,rr),rr
