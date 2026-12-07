"""Mass-lumped P1 surface finite elements for the frozen guidance equations.

Natural outer-boundary treatment is zero normal flux (Neumann). The stiffness
matrix is the standard cotangent P1 Laplace--Beltrami matrix on the triangulated
surface; reaction/source terms use vertex-area mass lumping. The same operator
is used for phi and w, preserving the frozen identity phi = 1-w numerically.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .surface_mesh import SurfaceMesh


@dataclass(frozen=True)
class FEMMatrices:
    stiffness: sp.csr_matrix
    mass_lumped: np.ndarray


def assemble_p1(mesh: SurfaceMesh) -> FEMMatrices:
    p = mesh.xyz
    n = len(p)
    rows=[]; cols=[]; vals=[]
    diag = np.zeros(n, float)
    mass = np.zeros(n, float)

    def add_off(i,j,w):
        rows.extend((i,j)); cols.extend((j,i)); vals.extend((-w,-w))
        diag[i] += w; diag[j] += w

    for a,b,c in mesh.tri:
        pa,pb,pc = p[a],p[b],p[c]
        ab=pb-pa; ac=pc-pa
        area2=np.linalg.norm(np.cross(ab,ac))
        if area2 <= 1e-14:
            continue
        area=0.5*area2
        mass[[a,b,c]] += area/3.0
        # cotangent at each vertex; opposite-edge weights are cot/2.
        cot_a=np.dot(pb-pa, pc-pa)/area2
        cot_b=np.dot(pa-pb, pc-pb)/area2
        cot_c=np.dot(pa-pc, pb-pc)/area2
        add_off(b,c,0.5*cot_a)
        add_off(a,c,0.5*cot_b)
        add_off(a,b,0.5*cot_c)
    rows.extend(range(n)); cols.extend(range(n)); vals.extend(diag.tolist())
    K=sp.coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr()
    return FEMMatrices(stiffness=K, mass_lumped=mass)


def _system(mats: FEMMatrices, c_v: np.ndarray, ell_d: float, pi: float) -> sp.csr_matrix:
    c=np.asarray(c_v,float)
    if len(c) != len(mats.mass_lumped):
        raise ValueError("c_v length mismatch")
    if np.min(c) < -1e-12 or np.max(c) > 1+1e-12:
        raise ValueError("c_v must be in [0,1]")
    return (ell_d*ell_d*mats.stiffness +
            sp.diags(mats.mass_lumped*(1.0+pi*c), format='csr'))


def _apply_dirichlet(A: sp.csr_matrix, b: np.ndarray, ids: np.ndarray, value: float):
    ids=np.asarray(ids,int)
    if ids.size == 0:
        return A,b
    # Eliminate fixed columns from RHS then overwrite fixed rows.
    b = b - A[:, ids] @ np.full(ids.size, value)
    A=A.tolil(copy=True)
    for i in ids:
        A.rows[i]=[int(i)]
        A.data[i]=[1.0]
    # Zero fixed columns except diagonal; easiest robust route in CSC then back.
    A=A.tocsc()
    for i in ids:
        start,end=A.indptr[i],A.indptr[i+1]
        rr=A.indices[start:end]
        dd=A.data[start:end]
        dd[rr != i] = 0.0
    A.eliminate_zeros()
    A=A.tocsr()
    b[ids]=value
    return A,b


def solve_phi_surface(mesh: SurfaceMesh, c_v: np.ndarray, ell_d: float, pi: float,
                      *, mats: FEMMatrices | None=None,
                      outer_dirichlet: float | None=None) -> np.ndarray:
    if mats is None: mats=assemble_p1(mesh)
    c=np.asarray(c_v,float)
    A=_system(mats,c,ell_d,pi)
    b=mats.mass_lumped*(1.0-c)
    if outer_dirichlet is not None:
        A,b=_apply_dirichlet(A,b,np.flatnonzero(mesh.boundary),float(outer_dirichlet))
    return spla.spsolve(A,b)


def solve_w_surface(mesh: SurfaceMesh, c_v: np.ndarray, ell_d: float, pi: float,
                    *, mats: FEMMatrices | None=None) -> np.ndarray:
    if mats is None: mats=assemble_p1(mesh)
    c=np.asarray(c_v,float)
    A=_system(mats,c,ell_d,pi)
    b=mats.mass_lumped*(1.0+pi)*c
    return spla.spsolve(A,b)


def solve_w0_surface(mesh: SurfaceMesh, c_v: np.ndarray, ell_d: float,
                     *, mats: FEMMatrices | None=None) -> np.ndarray:
    return solve_w_surface(mesh,c_v,ell_d,0.0,mats=mats)


def solve_absorber_surface(mesh: SurfaceMesh, vessel: np.ndarray, ell_d: float,
                           *, mats: FEMMatrices | None=None) -> np.ndarray:
    """Reference absorber: phi=0 on vessel vertices, natural no-flux at ora."""
    if mats is None: mats=assemble_p1(mesh)
    vessel=np.asarray(vessel,bool)
    A=ell_d*ell_d*mats.stiffness + sp.diags(mats.mass_lumped,format='csr')
    b=mats.mass_lumped.copy()
    A,b=_apply_dirichlet(A,b,np.flatnonzero(vessel),0.0)
    return spla.spsolve(A,b)


def triangle_gradients(mesh: SurfaceMesh, values: np.ndarray) -> tuple[np.ndarray,np.ndarray]:
    """Return constant P1 surface gradient vector and triangle area for each face."""
    p=mesh.xyz; v=np.asarray(values,float)
    grads=np.zeros((len(mesh.tri),3),float); areas=np.zeros(len(mesh.tri),float)
    for k,(a,b,c) in enumerate(mesh.tri):
        pa,pb,pc=p[a],p[b],p[c]
        e1=pb-pa; e2=pc-pa
        G=np.array([[np.dot(e1,e1),np.dot(e1,e2)],
                    [np.dot(e1,e2),np.dot(e2,e2)]],float)
        rhs=np.array([v[b]-v[a], v[c]-v[a]],float)
        coef=np.linalg.solve(G,rhs)
        grads[k]=coef[0]*e1+coef[1]*e2
        areas[k]=0.5*np.linalg.norm(np.cross(e1,e2))
    return grads,areas


def vertex_gradients(mesh: SurfaceMesh, values: np.ndarray) -> np.ndarray:
    g,a=triangle_gradients(mesh,values)
    out=np.zeros((len(mesh.xyz),3),float); w=np.zeros(len(mesh.xyz),float)
    for k,tri in enumerate(mesh.tri):
        for i in tri:
            out[i]+=a[k]*g[k]; w[i]+=a[k]
    nz=w>0; out[nz]/=w[nz,None]
    # Explicitly remove radial numerical component.
    nrm=mesh.xyz/np.linalg.norm(mesh.xyz,axis=1)[:,None]
    out-=np.sum(out*nrm,axis=1)[:,None]*nrm
    return out
