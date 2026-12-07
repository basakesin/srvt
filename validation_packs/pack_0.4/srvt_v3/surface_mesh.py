"""Quasi-uniform triangulated spherical-cap meshes for SRVT v3 verification.

The mesh is generated from a hexagonal lattice in the tangent plane, triangulated
there, then mapped to a sphere with the exponential map.  The planar coordinates
are retained as material/geodesic coordinates for verification patterns.

This is a validation mesh utility. Production growth maps will move the same
material vertices according to the frozen F_t geometry after V0 constants close.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.spatial import Delaunay


@dataclass(frozen=True)
class SurfaceMesh:
    xyz: np.ndarray          # (N,3), current physical vertices, mm
    uv: np.ndarray           # (N,2), tangent-plane material coords, mm
    tri: np.ndarray          # (M,3), triangle indices
    boundary: np.ndarray     # (N,), outer-boundary vertex mask
    radius: float            # sphere radius, mm
    cap_radius: float        # geodesic cap radius, mm


def _sphere_exp_north(uv: np.ndarray, radius: float) -> np.ndarray:
    """Map tangent-plane vectors at the north pole to a sphere by Exp."""
    uv = np.asarray(uv, float)
    r = np.linalg.norm(uv, axis=1)
    theta = r / radius
    xyz = np.empty((len(uv), 3), float)
    scale = np.ones_like(r)
    nz = r > 0
    scale[nz] = radius * np.sin(theta[nz]) / r[nz]
    xyz[:, 0] = scale * uv[:, 0]
    xyz[:, 1] = scale * uv[:, 1]
    xyz[:, 2] = radius * np.cos(theta)
    return xyz


def make_spherical_cap(radius: float = 8.0, cap_radius: float = 4.0,
                       edge: float = 0.18) -> SurfaceMesh:
    """Create a quasi-uniform spherical-cap triangular mesh.

    Parameters are in mm. `edge` is the target tangent-plane nearest-neighbour
    spacing; actual surface edges differ slightly because of curvature.
    """
    if radius <= 0 or cap_radius <= 0 or edge <= 0:
        raise ValueError("radius, cap_radius and edge must be positive")
    if cap_radius >= np.pi * radius * 0.95:
        raise ValueError("cap_radius is too large for this generator")

    dy = edge * np.sqrt(3.0) / 2.0
    ys = np.arange(-cap_radius, cap_radius + 0.5 * dy, dy)
    pts = []
    for j, y in enumerate(ys):
        off = 0.5 * edge if (j % 2) else 0.0
        xs = np.arange(-cap_radius - edge, cap_radius + edge, edge) + off
        rr = np.sqrt(xs * xs + y * y)
        keep = rr <= cap_radius + 0.10 * edge
        for x in xs[keep]:
            pts.append((x, y))
    # Guarantee exact cap centre.
    pts.append((0.0, 0.0))
    uv = np.unique(np.round(np.asarray(pts, float), 12), axis=0)

    dela = Delaunay(uv)
    tri = dela.simplices.copy()
    cent = uv[tri].mean(axis=1)
    # Keep only triangles whose centroid lies inside the intended geodesic disk.
    tri = tri[np.linalg.norm(cent, axis=1) <= cap_radius]

    # Remove vertices that are no longer used and compact indexing.
    used = np.unique(tri.ravel())
    remap = -np.ones(len(uv), int)
    remap[used] = np.arange(len(used))
    uv = uv[used]
    tri = remap[tri]
    xyz = _sphere_exp_north(uv, radius)

    # Boundary = vertices belonging to an edge used by exactly one triangle.
    edges = np.sort(np.vstack((tri[:, [0,1]], tri[:, [1,2]], tri[:, [2,0]])), axis=1)
    ue, counts = np.unique(edges, axis=0, return_counts=True)
    bedges = ue[counts == 1]
    boundary = np.zeros(len(uv), bool)
    boundary[np.unique(bedges)] = True

    return SurfaceMesh(xyz=xyz, uv=uv, tri=tri, boundary=boundary,
                       radius=float(radius), cap_radius=float(cap_radius))


def edge_lengths(mesh: SurfaceMesh) -> np.ndarray:
    tri = mesh.tri
    e = np.vstack((tri[:, [0,1]], tri[:, [1,2]], tri[:, [2,0]]))
    e = np.unique(np.sort(e, axis=1), axis=0)
    return np.linalg.norm(mesh.xyz[e[:,0]] - mesh.xyz[e[:,1]], axis=1)


def vertex_adjacency(mesh: SurfaceMesh) -> list[np.ndarray]:
    n = len(mesh.xyz)
    neigh = [set() for _ in range(n)]
    for a,b,c in mesh.tri:
        neigh[a].update((b,c)); neigh[b].update((a,c)); neigh[c].update((a,b))
    return [np.fromiter(sorted(s), dtype=int) for s in neigh]


def adjacency_matrix(mesh: SurfaceMesh):
    """Symmetric unweighted CSR vertex adjacency."""
    import scipy.sparse as sp
    tri=mesh.tri
    e=np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]))
    e=np.unique(np.sort(e,axis=1),axis=0)
    rows=np.r_[e[:,0],e[:,1]]; cols=np.r_[e[:,1],e[:,0]]
    data=np.ones(len(rows),dtype=np.uint8)
    return sp.csr_matrix((data,(rows,cols)),shape=(len(mesh.xyz),len(mesh.xyz)))


def make_spherical_cap_sunflower(radius: float = 8.0, cap_radius: float = 4.0,
                                 edge: float = 0.18) -> SurfaceMesh:
    """Deterministic near-isotropic spherical-cap mesh from a sunflower disk set.

    This alternative avoids the six-fold directional bias of a hexagonal lattice.
    A regular boundary ring stabilises the cap edge; interior points use the golden
    angle and equal-area radial spacing before Delaunay triangulation.
    """
    if radius <= 0 or cap_radius <= 0 or edge <= 0:
        raise ValueError("radius, cap_radius and edge must be positive")
    area=np.pi*cap_radius*cap_radius
    # Equilateral triangular lattice vertex density = 2/(sqrt(3) h^2).
    n_int=max(32,int(round(area*2.0/(np.sqrt(3.0)*edge*edge))))
    ga=np.pi*(3.0-np.sqrt(5.0))
    k=np.arange(n_int,dtype=float)
    # Keep interior points inside 0.97R so boundary ring owns the hull.
    rr=0.97*cap_radius*np.sqrt((k+0.5)/n_int)
    th=k*ga
    uv=np.column_stack((rr*np.cos(th),rr*np.sin(th)))
    # Exact centre plus boundary ring at roughly target arc spacing.
    nb=max(24,int(np.ceil(2*np.pi*cap_radius/edge)))
    tb=np.linspace(0,2*np.pi,nb,endpoint=False)
    b=np.column_stack((cap_radius*np.cos(tb),cap_radius*np.sin(tb)))
    uv=np.vstack(([[0.0,0.0]],uv,b))
    dela=Delaunay(uv)
    tri=dela.simplices.copy()
    cent=uv[tri].mean(axis=1)
    tri=tri[np.linalg.norm(cent,axis=1)<=cap_radius]
    used=np.unique(tri.ravel()); remap=-np.ones(len(uv),int); remap[used]=np.arange(len(used))
    uv=uv[used]; tri=remap[tri]
    xyz=_sphere_exp_north(uv,radius)
    edges=np.sort(np.vstack((tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]])),axis=1)
    ue,cnt=np.unique(edges,axis=0,return_counts=True)
    bedges=ue[cnt==1]; boundary=np.zeros(len(uv),bool); boundary[np.unique(bedges)]=True
    return SurfaceMesh(xyz=xyz,uv=uv,tri=tri,boundary=boundary,radius=float(radius),cap_radius=float(cap_radius))
