"""Common-random-number replay: drive the clean-room MY-fixed with the numpy legacy random numbers
the shipped run_job draws (np.random.seed(705 + seq); per step rand(L, L) for Eden, then rand(N)
three times for theta, branching and the turn psi). With the same numbers the two codes must give
the same vessel mask; this separates rule differences from sampling differences."""
from __future__ import annotations

import numpy as np

from . import my_fixed as M


class Replay:
    def __init__(self, seed, L, discard_field_in_vessel_loop=False):
        np.random.seed(seed); self.L = L; self.k = 0; self.discard = discard_field_in_vessel_loop

    def next_field(self):
        self.k = 0
        return np.random.rand(self.L, self.L)

    def uniform(self, lo, hi, n):
        if self.k == 0 and self.discard:          # mode '-': run_job still draws rand(L, L) every step
            np.random.rand(self.L, self.L)
        u = np.random.rand(n); self.k += 1
        if self.k == 1:
            return lo + (hi - lo) * u               # theta = 2 pi rt
        self.k = 0
        return (hi - lo) / 2 * (2 * u - 1)          # psi = (pi/2 + half)(2 ru - 1)

    def random(self, n):
        self.k += 1
        return np.random.rand(n)


def _eden_replay(support, mask, p, rng):
    f = rng.next_field()
    nb = np.roll(support, 1, 0) | np.roll(support, -1, 0) | np.roll(support, 1, 1) | np.roll(support, -1, 1)
    support[~support & nb & mask & (p - f >= 0)] = True
    return support


def run(seq, mode, steps=20000, frame_every=100):
    seed = 705 + seq
    rp = Replay(seed, M.Fig5Config().L, discard_field_in_vessel_loop=(mode == '-'))
    orig = M.eden
    M.eden = _eden_replay
    try:
        o = M.run(M.Fig5Config(steps=steps), mode, seed, frame_every=frame_every, rng=rp)
    finally:
        M.eden = orig
    o['rng'] = 'replay of numpy legacy MT19937 seed %d in run_job order' % seed
    return o
