"""Replay: the clean-room MY-fixed fed the shipped code's random numbers reproduces YA-patched's
vessel mask exactly, in both astrocyte modes."""
import numpy as np
from srvt.v6 import ya_arms, replay


def test_replay_matches_ya_patched_plus():
    o = replay.run(0, '+', steps=3000, frame_every=3000)        # includes a K3 event (step 1320)
    y = ya_arms.run_ya('YA-patched', 0, 0, simulationLength=3000, memory_frame=1)
    assert o['branch_count'] == y['branch_count'] and np.array_equal(o['cells'], y['cells'])


def test_replay_matches_ya_patched_minus():
    o = replay.run(1, '-', steps=1500, frame_every=1500)
    y = ya_arms.run_ya('YA-patched', 1, 1, simulationLength=1500, memory_frame=1)
    assert o['branch_count'] == y['branch_count'] and np.array_equal(o['cells'], y['cells'])
