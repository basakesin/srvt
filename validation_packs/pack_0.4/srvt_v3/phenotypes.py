"""Automated phenotype instrumentation for planar MY-fixed V6.

The orientation routines follow Yoshimura et al.'s reported image-quantification
principles: local 2-D FFT orientation and axial angles.  They are intentionally
kept separate from V6 pass/fail thresholds until the published realization
spread/reference extraction is locked.
"""
from __future__ import annotations
import numpy as np
from scipy.ndimage import gaussian_filter


def axial_diff(a: np.ndarray, b: float | np.ndarray) -> np.ndarray:
    return 0.5*np.angle(np.exp(2j*(np.asarray(a)-b)))


def fft_axial_orientation(img: np.ndarray, *, n_angle: int=180, power_exponent: float=10.0) -> float:
    """Vessel direction in [0,pi), from FFT angular power plus pi/2."""
    a=np.asarray(img,float)
    if a.ndim!=2: raise ValueError('2-D image required')
    a=a-a.mean()
    # Taper to reduce crop-boundary axes.
    wy=np.hanning(a.shape[0]); wx=np.hanning(a.shape[1]); a=a*wy[:,None]*wx[None,:]
    F=np.fft.fftshift(np.fft.fft2(a)); P=np.abs(F)
    y,x=np.indices(P.shape); cy=(P.shape[0]-1)/2; cx=(P.shape[1]-1)/2
    yy=y-cy; xx=x-cx; rr=np.hypot(xx,yy)
    th=np.mod(np.arctan2(yy,xx),np.pi)
    # remove DC and extreme edge ring
    good=(rr>=2)&(rr<=0.45*min(P.shape))
    bins=np.linspace(0,np.pi,n_angle+1)
    prof=np.zeros(n_angle,float)
    for k in range(n_angle):
        m=good&(th>=bins[k])&(th<bins[k+1])
        if np.any(m): prof[k]=P[m].mean()
    ang=0.5*(bins[:-1]+bins[1:])
    w=np.maximum(prof,0)**power_exponent
    if not np.any(w>0): return float('nan')
    spectral=0.5*np.angle(np.sum(w*np.exp(2j*ang)))
    if spectral<0: spectral+=np.pi
    return float(np.mod(spectral+np.pi/2,np.pi))


def crop_square(img: np.ndarray, cy: float, cx: float, side: float) -> np.ndarray:
    h=side/2; y0=max(0,int(np.floor(cy-h))); y1=min(img.shape[0],int(np.ceil(cy+h)))
    x0=max(0,int(np.floor(cx-h))); x1=min(img.shape[1],int(np.ceil(cx+h)))
    return img[y0:y1,x0:x1]


def yoshimura_roi_angles(cells: np.ndarray, fovea: np.ndarray, disc: np.ndarray) -> dict[str,float]:
    """Eight FAZ-adjacent ROI orientations with square side = half OD-FAZ distance."""
    D=float(np.linalg.norm(disc-fovea)); side=0.5*D
    # Coordinates are (y,x). Disc is nasal/right of fovea in frozen planar setup.
    offsets={
      'distal_temporal':(0,-0.75*D),'proximal_temporal':(0,-0.25*D),
      'proximal_nasal':(0,0.25*D),'distal_nasal':(0,0.75*D),
      'distal_superior':(-0.75*D,0),'proximal_superior':(-0.25*D,0),
      'proximal_inferior':(0.25*D,0),'distal_inferior':(0.75*D,0),
    }
    out={}
    for name,(dy,dx) in offsets.items():
        roi=crop_square(cells,fovea[0]+dy,fovea[1]+dx,side)
        out[name]=fft_axial_orientation(roi) if min(roi.shape)>=16 and roi.sum()>5 else float('nan')
    return out


def faz_occupancy(cells: np.ndarray, fovea: np.ndarray, radius_cells: float) -> float:
    y,x=np.indices(cells.shape); rr=np.hypot(y-fovea[0],x-fovea[1])
    m=rr<=radius_cells
    return float(np.mean(np.asarray(cells)[m]>0))


def support_arrival_asymmetry(support: np.ndarray, fovea: np.ndarray, D: float) -> dict[str,float]:
    """Snapshot descriptor: support extent nasal vs temporal along horizontal band."""
    y,x=np.indices(support.shape); band=np.abs(y-fovea[0])<=0.15*D
    nasal=band&(x>=fovea[1]); temporal=band&(x<fovea[1])
    xn=(x[nasal & support]-fovea[1]) if np.any(nasal&support) else np.array([])
    xt=(fovea[1]-x[temporal & support]) if np.any(temporal&support) else np.array([])
    return {'nasal_extent':float(xn.max()) if xn.size else 0.0,
            'temporal_extent':float(xt.max()) if xt.size else 0.0}


def temporal_corridor_score(cells: np.ndarray, support: np.ndarray, fovea: np.ndarray,
                            D: float, faz_radius: float) -> float:
    """Fraction of a horizontal temporal corridor that is supported yet avascular.

    This is a screening score for the transient linear avascular-area phenotype,
    not yet a frozen V6 gate.
    """
    y,x=np.indices(cells.shape); cy,cx=fovea
    corridor=(np.abs(y-cy)<=0.12*D)&(x<cx-faz_radius)&(x>cx-1.4*D)
    eligible=corridor&support
    if not np.any(eligible): return float('nan')
    return float(np.mean(np.asarray(cells)[eligible]==0))


def front_notch_index(support: np.ndarray, disc: np.ndarray, n_sector: int=72) -> float:
    """Largest negative residual of support front after 3-sector circular smoothing."""
    y,x=np.indices(support.shape); dy=y-disc[0]; dx=x-disc[1]
    r=np.hypot(dx,dy); a=np.mod(np.arctan2(dy,dx),2*np.pi)
    front=np.full(n_sector,np.nan)
    for k in range(n_sector):
        lo=2*np.pi*k/n_sector; hi=2*np.pi*(k+1)/n_sector
        m=support&(a>=lo)&(a<hi)
        if np.any(m): front[k]=np.quantile(r[m],.95)
    if np.sum(np.isfinite(front))<n_sector*.8: return float('nan')
    # fill rare gaps by median before circular smoothing
    f=front.copy(); f[~np.isfinite(f)]=np.nanmedian(f)
    sm=(np.roll(f,1)+f+np.roll(f,-1))/3
    resid=f-sm
    return float(-np.min(resid)/np.nanmedian(f))


def snapshot_metrics(snap: dict, fovea: np.ndarray, disc: np.ndarray,
                     faz_radius_cells: float) -> dict:
    cells=snap['cells']; support=snap['support']; D=float(np.linalg.norm(disc-fovea))
    angles=yoshimura_roi_angles(cells,fovea,disc)
    out={
      'faz_occupancy':faz_occupancy(cells,fovea,faz_radius_cells),
      'temporal_corridor_score':temporal_corridor_score(cells,support,fovea,D,faz_radius_cells),
      'notch_index':front_notch_index(support,disc),
      **support_arrival_asymmetry(support,fovea,D),
    }
    out.update({f'angle_{k}':v for k,v in angles.items()})
    return out
