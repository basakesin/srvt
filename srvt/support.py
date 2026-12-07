"""
srvt.support — astrocyte support front (spec Section 3), continuous-time form of the per-step rule
P = 1 - exp(-r_A dt).

Every candidate site (unoccupied, with an occupied neighbour) carries an Exp(1) threshold E. Its clock
starts when its first neighbour is occupied; it is occupied when the hazard accumulated since then,
H = integral of r_A dt, reaches E. Rates are held constant within a model step and the events inside a
step are processed in time order, so a site occupied mid-step starts its neighbours' clocks at once.
With constant rates this is site first-passage percolation, T_j = min_i T_i + E_j / r_j, and the front
speed is exactly proportional to r_A: the lattice factor c is one number per mesh type, independent of
r_A dt, of the time step and of growth.

SupportFront.step(t0, dt, rate)  advance from t0 to t0 + dt; rate(idx) -> r_A at those vertices (1/day)
SupportFront.T                   occupation times (inf = not yet occupied)
fpp_static(mesh, seeds, r, E)    exact occupation times for time-constant rates (Dijkstra), for tests
"""
import heapq
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra


class SupportFront:
    def __init__(self, mesh, occ0, rng, E=None):
        A = mesh.adj.tocsr()
        self.ptr, self.nb = A.indptr, A.indices
        n = mesh.n
        self.n = n
        self.rng = rng
        self.E = E if E is not None else None                    # optional pre-drawn thresholds (tests)
        self.T = np.full(n, np.inf)
        self.state = np.zeros(n, np.int8)                         # 0 free, 1 candidate, 2 occupied
        self.thr = np.zeros(n)
        self.H = np.zeros(n)
        self.t_start = np.full(n, np.inf)
        occ0 = np.flatnonzero(occ0)
        self.T[occ0] = 0.0
        self.state[occ0] = 2
        nbrs = self._neighbours(occ0)
        new = np.unique(nbrs[self.state[nbrs] == 0])
        self._make_candidates(new, 0.0)
        self.cand = new

    def _neighbours(self, idx):
        if len(idx) == 0:
            return np.zeros(0, np.int64)
        deg = self.ptr[idx + 1] - self.ptr[idx]
        start = np.repeat(self.ptr[idx], deg)
        off = np.arange(deg.sum()) - np.repeat(np.cumsum(deg) - deg, deg)
        return self.nb[start + off]

    def _make_candidates(self, idx, t):
        self.state[idx] = 1
        self.t_start[idx] = t
        self.H[idx] = 0.0
        self.thr[idx] = self.E[idx] if self.E is not None else self.rng.exponential(size=len(idx))

    def step(self, t0, dt, rate):
        t1 = t0 + dt
        c = self.cand[self.state[self.cand] == 1]
        r = rate(c)
        start = np.maximum(t0, self.t_start[c])
        with np.errstate(divide='ignore', invalid='ignore'):
            tau = np.where(r > 0, start + (self.thr[c] - self.H[c]) / r, np.inf)
        rate_of = dict(zip(c.tolist(), r.tolist()))
        heap = [(a, b) for a, b in zip(tau[tau < t1].tolist(), c[tau < t1].tolist())]
        heapq.heapify(heap)
        new_c = []
        state, ptr, nb, thr, T = self.state, self.ptr, self.nb, self.thr, self.T
        while heap:
            tj, j = heapq.heappop(heap)
            if state[j] != 1:
                continue
            state[j] = 2
            T[j] = tj
            ks = nb[ptr[j]:ptr[j + 1]]
            ks = ks[state[ks] == 0]
            if len(ks) == 0:
                continue
            self._make_candidates(ks, tj)
            rk = rate(ks)
            for k, rr, e in zip(ks.tolist(), rk.tolist(), thr[ks].tolist()):
                rate_of[k] = rr
                new_c.append(k)
                if rr > 0:
                    tk = tj + e / rr
                    if tk < t1:
                        heapq.heappush(heap, (tk, k))
        allc = np.concatenate([c, np.asarray(new_c, np.int64)])
        allc = allc[state[allc] == 1]
        rr = np.array([rate_of[k] for k in allc.tolist()]) if len(allc) else np.zeros(0)
        self.H[allc] += rr * (t1 - np.maximum(t0, self.t_start[allc]))
        self.cand = np.unique(allc)
        return self

    @property
    def occupied(self):
        return self.state == 2


def fpp_static(mesh, seeds, r, E):
    """Site first-passage times for constant rates r (per vertex) and thresholds E: Dijkstra on the
    directed graph with weight(i -> j) = E_j / r_j, sources = seed vertices at time 0."""
    A = mesh.adj.tocoo()
    w = E[A.col] / r[A.col]
    G = sp.csr_matrix((w, (A.row, A.col)), shape=A.shape)
    return dijkstra(G, directed=True, indices=np.flatnonzero(seeds), min_only=True)
