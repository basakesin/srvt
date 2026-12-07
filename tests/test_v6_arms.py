"""V6 arm checks: YA-patched differs from the shipped code only from the first K3 event on;
clean-room kernel equals the shipped kernel; statistics pipeline runs."""
import numpy as np
from srvt.v6 import ya_arms, my_fixed, stats


def test_patch_is_minimal():
    p = ya_arms.run_ya('YA-patched', 0, 0, simulationLength=1500, memory_frame=6)
    o = ya_arms.run_ya('YA-original', 0, 0, simulationLength=1500, memory_frame=6)
    first = p['k3_events'][0][0] if p['k3_events'] else 10 ** 9
    for k in range(7):
        if (k * 250) <= first:
            assert np.array_equal(p['cells_frames'][k], o['cells_frames'][k])


def test_kernel_matches_shipped():
    P, F = ya_arms.fig5_setup()
    K_ship = ya_arms.YB.make_oxygenKernel(1.0, 1.0, 0.1, 512, 0.1)
    K_cr = my_fixed.kernel(my_fixed.Fig5Config())
    assert np.max(np.abs(K_ship - K_cr)) < 1e-10 * np.max(K_ship)


def test_support_rule_matches_shipped():
    P, F = ya_arms.fig5_setup()
    fov, disc, u_od, support, mask, p_eden, tips = my_fixed.setup(my_fixed.Fig5Config())
    assert np.array_equal(support, F['gamma_instant_init'] > 0)
    assert np.array_equal(mask, F['mask'] > 0)
    assert np.allclose(np.clip(p_eden, 0, None), np.clip(P['p_eden'] - F['inhibitor'], 0, None))
    assert np.allclose(u_od, F['oxygen_OD_base'])


def test_stats_pipeline():
    o = my_fixed.run(my_fixed.Fig5Config(steps=600), '+', 1, frame_every=200)
    s = stats.run_statistics(o)
    assert s['vessel_area'] > 10 and 'strip_distal_nasal' in s and len(s) > 60


def test_fft_orientation_axis():
    img = np.zeros((40, 40)); img[:, 20] = 1                 # vertical line
    th, _ = stats.fft_orientation(img)
    assert abs(np.sin(th - np.pi / 2)) < 0.05
    img = np.zeros((40, 40)); img[20, :] = 1                 # horizontal line
    th, _ = stats.fft_orientation(img)
    assert abs(np.sin(th)) < 0.05
