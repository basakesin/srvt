"""Seeds, restart validation and joint power."""
import json
import numpy as np
from srvt.v6 import pilot, power


def test_mode_seeds_never_collide():
    s = {json.dumps(pilot.my_seed(m, i)) for m in '+-' for i in range(5000)}
    assert len(s) == 10000
    assert pilot.my_seed('+', 3) == 3_000_003 and pilot.my_seed('-', 3) == 3_001_003   # recorded pilot


def test_invalid_record_is_rerun(tmp_path):
    name, msg = pilot.run_task('MY-fixed', '+', 21, tmp_path, steps=300)
    assert msg != 'skipped'
    assert pilot.run_task('MY-fixed', '+', 21, tmp_path, steps=300)[1] == 'skipped'
    j = tmp_path / (name + '.json'); r = json.loads(j.read_text()); r['steps'] = 999; j.write_text(json.dumps(r))
    assert pilot.run_task('MY-fixed', '+', 21, tmp_path, steps=300)[1] != 'skipped'     # mismatched -> rerun
    assert (tmp_path / (name + '.json.invalid')).exists()


def test_joint_power_is_product_for_independent_modes():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(40, 6)); Y = rng.normal(size=(40, 6)); c = np.array([1, 1, 0, 0, 0, 0], bool)
    g = (X, Y, c, Y.std(0, ddof=1))
    j, e = power.joint_power([g, g], 700, n_boot=60, n_sim=200, seed=1)
    assert j <= min(e) + 1e-12 and abs(j - e[0] * e[1]) < 0.05


def test_formal_ya_modes_never_share_a_seed():
    seeds = {(m, pilot.expected_seed('YA-patched', m, i)) for m in '+-' for i in range(40, 5000)}
    plus = {s for m, s in seeds if m == '+'}; minus = {s for m, s in seeds if m == '-'}
    assert not plus & minus
    assert pilot.expected_seed('YA-patched', '-', 25) == 730          # pilot rule kept below index 40


def test_manifest_is_checked_on_restart(tmp_path):
    name, _ = pilot.run_task('MY-fixed', '+', 22, tmp_path, steps=300)
    j = tmp_path / (name + '.json'); r = json.loads(j.read_text())
    assert r['source_manifest_sha256'] and r['source_manifest_sha256'] != 'unversioned'
    r['source_manifest_sha256'] = '0' * 64; j.write_text(json.dumps(r))
    assert pilot.run_task('MY-fixed', '+', 22, tmp_path, steps=300)[1] != 'skipped'


def test_retro_runs_net_approach():
    from srvt.v6 import stats
    # one segment moving straight towards the disc at (0, 100), from x = 40 to x = 60 in 10 pieces
    P = np.array([[0, 0, 41 + 2 * k, 0, 2, 2.0] for k in range(10)], float)
    runs = stats.retro_runs(P, disc=(0, 100), r_min=0)
    assert len(runs) == 1 and abs(runs[0]['path_cells'] - 20) < 1e-9 and abs(runs[0]['net_towards_disc_cells'] - 20) < 1e-9
