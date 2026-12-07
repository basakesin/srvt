"""Triangle meshes for the SRVT field and support-front solvers (spec Section 5, v3.0.2).

blue-noise   random points relaxed by umbrella (Laplacian) smoothing with re-triangulation:
             no lattice direction; one realisation per mesh seed (production: mean edge 25 um).
regular      equilateral-lattice reference meshes (g_ref table).
Spherical caps are triangulated as the Delaunay triangulation on the sphere, computed exactly as
the planar Delaunay triangulation of the stereographic image (circles map to circles).

TriMesh holds vertices X (n, 3), triangles, lumped vertex areas m, cotangent stiffness K (P1
Laplace-Beltrami), vertex adjacency, edge lengths, per-vertex mean incident edge length, and
gradient recovery / point location helpers.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.spatial import Delaunay, cKDTree


class TriMesh:
    def __init__(self, X, tri, kind='mesh', seed=0, h_target=None, planar=False, R=None):
        self.X = np.ascontiguousarray(X, float)
        if self.X.shape[1] == 2:
            self.X = np.c_[self.X, np.zeros(len(self.X))]
        self.tri = np.ascontiguousarray(tri, np.int64)
        self.n = len(self.X)
        self.kind, self.seed, self.h_target, self.planar, self.R = kind, seed, h_target, planar, R
        self._assemble()

    def _assemble(self):
        X, T, n = self.X, self.tri, self.n
        a, b, c = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
        cr = np.cross(b - a, c - a)
        A2 = np.linalg.norm(cr, axis=1)
        self.tri_area = 0.5 * A2
        self.m = np.bincount(T.ravel(), weights=np.repeat(self.tri_area / 3, 3), minlength=n)
        cot = lambda u, v: np.einsum('ij,ij->i', u, v) / A2
        ca, cb, cc = cot(b - a, c - a), cot(a - b, c - b), cot(a - c, b - c)
        I = np.r_[T[:, 1], T[:, 0], T[:, 0]]; J = np.r_[T[:, 2], T[:, 2], T[:, 1]]
        w = 0.5 * np.r_[ca, cb, cc]
        W = sp.coo_matrix((np.r_[w, w], (np.r_[I, J], np.r_[J, I])), shape=(n, n)).tocsr()
        self.K = (sp.diags(np.asarray(W.sum(1)).ravel()) - W).tocsr()
        self.n_positive_offdiag = int((W.data < 0).sum() // 2)         # obtuse pairs (K_ij > 0)
        E = np.unique(np.sort(np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], axis=1), axis=0)
        self.edges = E
        self.edge_len = np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1)
        self.adj = sp.coo_matrix((np.ones(2 * len(E), np.int8), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])),
                                 shape=(n, n)).tocsr()
        deg = np.bincount(E.ravel(), minlength=n)
        self.vertex_edge_len = np.bincount(E.ravel(), weights=np.repeat(self.edge_len, 2), minlength=n) / np.maximum(deg, 1)
        # P1 gradient operator per triangle: grad u = sum_k u_k g_k
        nrm = cr / A2[:, None]
        self.tri_normal = nrm
        self.G = [np.cross(nrm, c - b) / A2[:, None], np.cross(nrm, a - c) / A2[:, None], np.cross(nrm, b - a) / A2[:, None]]
        # boundary vertices
        E3 = np.sort(np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], axis=1)
        ue, cnt = np.unique(E3, axis=0, return_counts=True)
        self.boundary = np.zeros(n, bool); self.boundary[ue[cnt == 1].ravel()] = True
        self._tree = None; self._dela = None

    @property
    def mesh_id(self):
        from .provenance import mesh_id
        return mesh_id(self.kind, self.edge_len.mean(), self.seed, self.n)

    def tri_grad(self, u):
        T = self.tri
        return u[T[:, 0], None] * self.G[0] + u[T[:, 1], None] * self.G[1] + u[T[:, 2], None] * self.G[2]

    def vertex_grad(self, u):
        g = self.tri_grad(u) * self.tri_area[:, None]
        out = np.zeros((self.n, 3))
        for k in range(3):
            np.add.at(out, self.tri[:, k], g)
        out /= np.maximum(3 * self.m, 1e-300)[:, None]
        if not self.planar:                                  # tangential projection on the sphere
            nr = self.X / np.linalg.norm(self.X, axis=1)[:, None]
            out -= np.sum(out * nr, 1)[:, None] * nr
        return out

    def locate(self, P):
        """Triangle index and barycentric weights of points P (planar meshes: exact Delaunay
        point location on the mesh triangles; spheres: nearest-vertex fan search)."""
        P = np.atleast_2d(P)
        if P.shape[1] == 2:
            P = np.c_[P, np.zeros(len(P))]
        if self._tree is None:
            self._tree = cKDTree(self.X)
            vt = [[] for _ in range(self.n)]
            for t, (i, j, k) in enumerate(self.tri):
                vt[i].append(t); vt[j].append(t); vt[k].append(t)
            self._vt = vt
        _, near = self._tree.query(P, k=8)
        tri_idx = np.full(len(P), -1); bary = np.zeros((len(P), 3))
        for p in range(len(P)):
            best = None
            for v in near[p]:
                for t in self._vt[v]:
                    a, b, c = self.X[self.tri[t]]
                    nn = np.cross(b - a, c - a); nn /= np.linalg.norm(nn)
                    q = P[p] - np.dot(P[p] - a, nn) * nn
                    M = np.c_[b - a, c - a]
                    l, *_ = np.linalg.lstsq(M, q - a, rcond=None)
                    w = np.array([1 - l.sum(), l[0], l[1]])
                    if w.min() >= -1e-9:
                        best = (t, w); break
                if best:
                    break
            if best:
                tri_idx[p], bary[p] = best
        return tri_idx, bary

    def interp_vec(self, V, P, outside='raise'):
        """Interpolate vertex vectors V at points P. A point outside the mesh never gets a silent zero:
        outside='raise' (default) raises; outside='nan' returns NaN for it, for the caller to apply
        the boundary rule of the model (no-flux at the ora)."""
        t, w = self.locate(P)
        out = np.einsum('pk,pkd->pd', w, V[self.tri[np.maximum(t, 0)]])
        bad = t < 0
        if bad.any():
            if outside == 'raise':
                raise ValueError('%d point(s) outside the mesh, e.g. %s' % (bad.sum(), np.atleast_2d(P)[bad][0]))
            out[bad] = np.nan
        return out


# --------------------------------------------------------------------------- generators
def _umbrella(P, tri, fixed, project):
    n = len(P)
    E = np.r_[tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]
    A = sp.coo_matrix((np.ones(2 * len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(n, n)).tocsr()
    A.data[:] = 1.0
    Q = (A @ P) / np.asarray(A.sum(1))
    Q[fixed] = P[fixed]
    return project(Q)


def rect_blue(W, H, h, seed=0, n_relax=10, h_fix=True):
    """Blue-noise planar mesh of [0,W] x [0,H], mean edge ~ h (vertex density 2/(sqrt3 h^2))."""
    rng = np.random.default_rng(seed)
    nb = lambda L: max(2, int(round(L / h)))
    bx = np.linspace(0, W, nb(W) + 1); by = np.linspace(0, H, nb(H) + 1)
    B = np.unique(np.r_[np.c_[bx, 0 * bx], np.c_[bx, 0 * bx + H], np.c_[0 * by, by], np.c_[0 * by + W, by]], axis=0)
    n_in = int(round(W * H * 2 / (np.sqrt(3) * h * h))) - len(B) // 2
    m = 0.5 * h
    I = np.c_[rng.uniform(m, W - m, n_in), rng.uniform(m, H - m, n_in)]
    P = np.r_[B, I]; fixed = np.zeros(len(P), bool); fixed[:len(B)] = True
    clip = lambda Q: np.c_[np.clip(Q[:, 0], m * 0.3, W - m * 0.3), np.clip(Q[:, 1], m * 0.3, H - m * 0.3)] * (~fixed[:, None]) + Q * fixed[:, None]
    for _ in range(n_relax):
        P = _umbrella(P, Delaunay(P).simplices, fixed, clip)
    return TriMesh(P, Delaunay(P).simplices, kind='rect-blue', seed=seed, h_target=h, planar=True)


def rect_regular(W, H, h):
    """Equilateral triangular lattice on [0,W] x [0,H] (reference mesh)."""
    dy = h * np.sqrt(3) / 2
    ys = np.arange(0, H + 1e-9, dy)
    pts = []
    for j, y in enumerate(ys):
        xs = np.arange(0, W + 1e-9, h) + (0.5 * h if j % 2 else 0.0)
        xs = xs[xs <= W + 1e-9]
        if j % 2:
            xs = np.r_[0.0, xs[xs < W - 0.25 * h], W]
        pts.append(np.c_[xs, np.full(len(xs), y)])
    P = np.vstack(pts)
    return TriMesh(P, Delaunay(P).simplices, kind='rect-regular', seed=0, h_target=h, planar=True)


def _stereo(X, R):
    """Stereographic projection from the south pole of the sphere |X| = R."""
    return 2 * R * X[:, :2] / (R + X[:, 2:3])


def cap_blue(R, theta_max, h, seed=0, n_relax=10):
    """Blue-noise spherical cap mesh (sphere radius R, cap angle theta_max about +z), mean edge ~ h."""
    rng = np.random.default_rng(seed)
    area = 2 * np.pi * R * R * (1 - np.cos(theta_max))
    nb = int(np.ceil(2 * np.pi * R * np.sin(theta_max) / h))
    tb = np.linspace(0, 2 * np.pi, nb, endpoint=False)
    B = np.c_[R * np.sin(theta_max) * np.cos(tb), R * np.sin(theta_max) * np.sin(tb), np.full(nb, R * np.cos(theta_max))]
    n_in = int(round(area * 2 / (np.sqrt(3) * h * h))) - nb // 2
    tm = theta_max - 0.5 * h / R
    z = rng.uniform(np.cos(tm), 1.0, n_in); ph = rng.uniform(0, 2 * np.pi, n_in); s = np.sqrt(1 - z * z)
    I = R * np.c_[s * np.cos(ph), s * np.sin(ph), z]
    P = np.r_[B, I]; fixed = np.zeros(len(P), bool); fixed[:nb] = True
    zmin = R * np.cos(tm + 0.35 * h / R)

    def project(Q):
        Q = R * Q / np.linalg.norm(Q, axis=1)[:, None]
        low = (~fixed) & (Q[:, 2] < zmin)
        if low.any():                       # keep interior points inside the boundary ring
            q = Q[low]; rr = np.hypot(q[:, 0], q[:, 1]); sz = np.sqrt(R * R - zmin * zmin)
            Q[low] = np.c_[q[:, 0] / rr * sz, q[:, 1] / rr * sz, np.full(low.sum(), zmin)]
        return Q
    for _ in range(n_relax):
        P = _umbrella(P, Delaunay(_stereo(P, R)).simplices, fixed, project)
    tri = Delaunay(_stereo(P, R)).simplices
    # orient triangles outward
    a, b, c = P[tri[:, 0]], P[tri[:, 1]], P[tri[:, 2]]
    flip = np.einsum('ij,ij->i', np.cross(b - a, c - a), a) < 0
    tri[flip] = tri[flip][:, [0, 2, 1]]
    return TriMesh(P, tri, kind='cap-blue', seed=seed, h_target=h, planar=False, R=R)


def geodesic_dist(M, p):
    """Great-circle distance from point p (3-vector on the sphere) to every vertex."""
    R = M.R
    return R * np.arccos(np.clip(M.X @ p / R ** 2, -1, 1))
