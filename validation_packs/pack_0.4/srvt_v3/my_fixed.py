"""Independent clean-room implementation of the frozen MY-fixed mechanism.

This module is written from the equations and constants frozen in SPEC_LOCKED.md.
It does not import or copy the authors' supplementary implementation.  Its first
purpose is V6 reproduction in the published planar geometry.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.special import k0


@dataclass(frozen=True)
class MYFixedConfig:
    L: int = 1024
    dx: float = 0.1
    dt: float = 0.01
    steps: int = 20_000
    alpha: float = 0.65
    beta: float = 0.055
    u_branch: float = 15.0
    u_migration: float = 15.0
    k_xi: float = 2.0
    p_branch: float = 0.0025
    screen_ratio: float = 1.0  # d0/Du
    u0: float = 1.0
    source_radius: float = 0.1
    od_fovea_cells: float = 100.0
    p_eden: float = 0.031
    support_initial_radius: float = 20.0
    support_mask_radius: float = 500.0
    initial_tip_radius: float = 10.0
    n_initial_tips: int = 10
    branch_angle_deg: float = 72.0
    branch_moveaway_cells: float = 1.0
    faz_radius_cells: float = 10.0
    inhibitor_diffusion_cells: float = 60.0


def _periodic_delta(a: np.ndarray, b: float, L: int) -> np.ndarray:
    d = a - b
    return (d + L/2.0) % L - L/2.0


def screened_kernel(cfg: MYFixedConfig) -> np.ndarray:
    """Periodic-grid sampled 2-D screened-source kernel K0, regularised in r<r0."""
    L=cfg.L
    idx=np.arange(L,dtype=float)
    d=np.minimum(idx, L-idx)*cfg.dx
    yy,xx=np.meshgrid(d,d,indexing='ij')
    r=np.sqrt(xx*xx+yy*yy)
    lam=np.sqrt(cfg.screen_ratio)
    ker=np.empty_like(r)
    inside=r<cfg.source_radius
    ker[inside]=cfg.u0
    # Fundamental screened-diffusion solution outside a finite source disk.
    denom=k0(lam*cfg.source_radius)
    ker[~inside]=cfg.u0*k0(lam*r[~inside])/denom
    return ker


def _distance_grid(cfg: MYFixedConfig, centre: tuple[float,float], periodic: bool=False):
    y,x=np.indices((cfg.L,cfg.L),dtype=float)
    cy,cx=centre
    if periodic:
        dy=_periodic_delta(y,cy,cfg.L); dx=_periodic_delta(x,cx,cfg.L)
    else:
        dy=y-cy; dx=x-cx
    return np.sqrt(dx*dx+dy*dy)


def initialise(cfg: MYFixedConfig):
    L=cfg.L
    fovea=np.array([L/2.0,L/2.0])
    disc=np.array([L/2.0,L/2.0+cfg.od_fovea_cells])
    rdisc=_distance_grid(cfg,tuple(disc),periodic=True)
    rfov=_distance_grid(cfg,tuple(fovea),periodic=False)

    # Disc oxygen contribution and dynamic support initial state.
    od_supply=cfg.u_branch*np.exp(-(rdisc/cfg.initial_tip_radius)**2)
    support=(rdisc<cfg.support_initial_radius)
    mask=(rfov<cfg.support_mask_radius)
    coef=1.0/((cfg.inhibitor_diffusion_cells/cfg.faz_radius_cells)**2-1.0)
    C=np.exp(coef*(1.0-(rfov/cfg.faz_radius_cells)**2))
    eden_prob=np.clip(cfg.p_eden*(1.0-C),0.0,1.0)

    ang=np.arange(cfg.n_initial_tips)*2*np.pi/cfg.n_initial_tips
    tips=np.column_stack((disc[0]+cfg.initial_tip_radius*np.sin(ang),
                          disc[1]+cfg.initial_tip_radius*np.cos(ang))).astype(float)
    prev=tips.copy()
    cells=np.zeros((L,L),dtype=np.uint8)
    iy=np.rint(tips[:,0]).astype(int)%L; ix=np.rint(tips[:,1]).astype(int)%L
    cells[iy,ix]=1
    return fovea,disc,od_supply,support,mask,eden_prob,tips,prev,cells


def migration_factor(u: np.ndarray, threshold: float, k: float) -> np.ndarray:
    u=np.asarray(u,float)
    return np.where(u<threshold,1.0,np.exp(-(u-threshold)/k))


def _grad_at_cells(field: np.ndarray, iy: np.ndarray, ix: np.ndarray, dx: float):
    L=field.shape[0]
    gx=(field[iy,(ix+1)%L]-field[iy,(ix-1)%L])/(2*dx)
    gy=(field[(iy+1)%L,ix]-field[(iy-1)%L,ix])/(2*dx)
    return gy,gx


def eden_step(support: np.ndarray, mask: np.ndarray, p: np.ndarray, rng: np.random.Generator):
    neigh=(np.roll(support,1,0)|np.roll(support,-1,0)|np.roll(support,1,1)|np.roll(support,-1,1))
    cand=(~support)&neigh&mask&(p>0)
    inds=np.flatnonzero(cand)
    if inds.size:
        take=rng.random(inds.size)<p.ravel()[inds]
        support.ravel()[inds[take]]=True
    return support


def _short_periodic_delta(new: np.ndarray, old: np.ndarray, L: int) -> np.ndarray:
    d=new-old
    return (d+L/2.0)%L-L/2.0


def run_my_fixed(cfg: MYFixedConfig, seed: int=20261017, snapshot_steps: tuple[int,...]=(), progress_every: int=0):
    """Run MY-fixed and return compact arrays/diagnostics.

    Random-number consumption need not reproduce the authors' exact seed path;
    V6 is a distributional/phenotypic reproduction, not a bitwise code clone.
    """
    rng=np.random.default_rng(seed)
    fovea,disc,od_supply,support,mask,eden_prob,tips,prev,cells=initialise(cfg)
    # Frozen specification branches from each tip's *last movement direction*.
    # Keep this state explicitly so branching (which changes tip count) cannot
    # desynchronise a parallel previous-position array. Initial headings are
    # radial from the disc.
    d0=_short_periodic_delta(tips,disc[None,:],cfg.L)
    last_heading=np.arctan2(d0[:,0],d0[:,1])
    kernel=screened_kernel(cfg)
    kernel_fft=np.fft.rfft2(kernel)

    def oxygen_from_cells():
        return np.fft.irfft2(np.fft.rfft2(cells)*kernel_fft,s=cells.shape).real+od_supply
    oxygen=oxygen_from_cells()
    snapshots={}
    branch_count=0

    for t in range(cfg.steps):
        support=eden_step(support,mask,eden_prob,rng)
        n=len(tips)
        iy=np.rint(tips[:,0]).astype(int)%cfg.L
        ix=np.rint(tips[:,1]).astype(int)%cfg.L
        u=oxygen[iy,ix]
        gamma=support[iy,ix].astype(float)
        xi=migration_factor(u,cfg.u_migration,cfg.k_xi)
        gy,gx=_grad_at_cells(oxygen,iy,ix,cfg.dx)
        theta=rng.uniform(0.0,2*np.pi,size=n)
        vy=gamma*xi*(cfg.alpha*np.sin(theta)-cfg.beta*gy)
        vx=gamma*xi*(cfg.alpha*np.cos(theta)-cfg.beta*gx)
        moved=np.column_stack(((tips[:,0]+cfg.dt*vy/cfg.dx)%cfg.L,
                               (tips[:,1]+cfg.dt*vx/cfg.dx)%cfg.L))

        do_branch=(u<cfg.u_branch)&(rng.random(n)<cfg.p_branch)
        new=[]
        new_heading=[]
        # Heading generated by this step, retained only for non-branching tips.
        step_delta=_short_periodic_delta(moved,tips,cfg.L)
        step_heading=np.arctan2(step_delta[:,0],step_delta[:,1])
        step_norm=np.linalg.norm(step_delta,axis=1)
        for i in range(n):
            if not do_branch[i]:
                new.append(moved[i])
                new_heading.append(step_heading[i] if step_norm[i]>1e-12 else last_heading[i])
                continue
            # Branch from current tip using the frozen last-movement heading.
            fwd=last_heading[i]
            half=np.deg2rad(cfg.branch_angle_deg/2.0)
            psi=rng.uniform(-(np.pi/2+half), np.pi/2+half)
            for sgn in (+1.0,-1.0):
                a=fwd+sgn*half+psi
                child=np.array([(tips[i,0]+cfg.branch_moveaway_cells*np.sin(a))%cfg.L,
                                (tips[i,1]+cfg.branch_moveaway_cells*np.cos(a))%cfg.L])
                new.append(child)
                new_heading.append(a)
            branch_count+=1
        new_tips=np.asarray(new,float)
        jy=np.rint(new_tips[:,0]).astype(int)%cfg.L
        jx=np.rint(new_tips[:,1]).astype(int)%cfg.L
        cells[jy,jx]=1
        prev=tips
        tips=new_tips
        last_heading=np.asarray(new_heading,float)
        oxygen=oxygen_from_cells()

        step=t+1
        if progress_every and step % progress_every == 0:
            print(f'MY-fixed step={step} tips={len(tips)} branches={branch_count} vessels={int(cells.sum())} support={int(support.sum())}', flush=True)
        if step in snapshot_steps:
            snapshots[step]={
                'cells':cells.copy(), 'support':support.copy(),
                'tips':tips.copy(), 'oxygen':oxygen.astype(np.float32,copy=True),
            }

    return {
      'cells':cells,'support':support,'tips':tips,'oxygen':oxygen,
      'fovea':fovea,'disc':disc,'branch_count':branch_count,
      'snapshots':snapshots,'seed':seed,'steps':cfg.steps,
    }


def rescaled_my_fixed_config(L: int, *, steps: int=20_000) -> MYFixedConfig:
    """Resolution-rescaled MY-fixed config preserving the frozen physical model domain.

    Grid-defined anatomical distances are scaled in pixels, while quantities already
    expressed in model-length units (e.g. source_radius=0.1) remain physical constants.
    This helper prevents accidental changes in V6 multi-resolution dry runs.
    """
    if L <= 0: raise ValueError('L must be positive')
    s=L/1024.0
    return MYFixedConfig(
        L=L, dx=0.1/s, dt=0.01, steps=steps,
        od_fovea_cells=100.0*s,
        support_initial_radius=20.0*s,
        support_mask_radius=500.0*s,
        initial_tip_radius=10.0*s,
        branch_moveaway_cells=1.0*s,
        faz_radius_cells=10.0*s,
        inhibitor_diffusion_cells=60.0*s,
        # source_radius is in model length, not pixels.
        source_radius=0.1,
        # One coarse pixel represents 1/s^2 canonical source pixels; scale u0 so
        # the discrete screened-kernel integral (258.3 at 1024^2) is preserved.
        u0=1.0/(s*s),
    )
