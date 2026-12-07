"""V10 reproducibility: same seed -> same statistics on Linux and Windows (10^-6 relative, or
|SMD| < 0.05). Runs short fixed-seed cases of the V6 arms and of the support front, writes output
hashes and statistics. Compare a Windows run with the Linux reference:
    python scripts/v10_repro.py results/v10_windows.json
    python scripts/v10_repro.py --compare results/v10_linux.json results/v10_windows.json
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def h(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


def cases():
    from srvt import provenance, mesh as ME, support as SU
    from srvt.v6 import my_fixed, ya_arms, stats
    from srvt import constants as K
    out = {'provenance': provenance.record('V10', bio_seed='fixed per case', c_eden=K.C_EDEN)}
    o = my_fixed.run(my_fixed.Fig5Config(steps=3000), '+', 3_000_000, frame_every=1000)
    s = stats.run_statistics(o)
    out['MY-fixed'] = dict(cells_sha=h(o['cells']), stats=s)
    r = ya_arms.run_ya('YA-patched', 0, 0, simulationLength=3000, memory_frame=3)
    r['records'] = stats.records_from_ya(r.pop('branches'))
    out['YA-patched'] = dict(cells_sha=h(r['cells']), stats=stats.run_statistics(r))
    S = ME.cap_blue(8.0, np.deg2rad(60.0), 0.05, seed=0)
    E = np.random.default_rng(5).exponential(size=S.n)
    seeds = np.linalg.norm(S.X[:, :2], axis=1) < 0.876
    from srvt import constants as K
    T = SU.fpp_static(S, seeds, K.V_A_MM_PER_DAY / (K.C_EDEN * S.vertex_edge_len), E)
    out['support'] = dict(mesh_id=S.mesh_id, mesh_sha=h(np.round(S.X, 9)), T_mean=float(np.mean(T[np.isfinite(T)])),
                          T_q=[float(q) for q in np.quantile(T[np.isfinite(T)], [0.1, 0.5, 0.9])])
    return out


def compare(a, b):
    A, B = json.load(open(a)), json.load(open(b)); worst = 0.0; rows = []; problems = []
    if A['provenance'].get('source_manifest_sha256') != B['provenance'].get('source_manifest_sha256'):
        problems.append('different source manifests: the two files were not made with the same code')
    if A['provenance'].get('c_eden') != B['provenance'].get('c_eden'):
        problems.append('different C_EDEN')
    for arm in ('MY-fixed', 'YA-patched'):
        same = A[arm]['cells_sha'] == B[arm]['cells_sha']
        keys = set(A[arm]['stats']) | set(B[arm]['stats'])
        for k in sorted(keys):
            v, w = A[arm]['stats'].get(k), B[arm]['stats'].get(k)
            fv = v is not None and np.isfinite(v); fw = w is not None and np.isfinite(w)
            if fv != fw:                                 # NaN or missing on one side only
                problems.append('%s %s: %r vs %r' % (arm, k, v, w)); continue
            if fv:
                worst = max(worst, abs(v - w) / max(abs(v), 1e-12))
        rows.append((arm, 'bitwise identical mask' if same else 'masks differ'))
    sup = abs(A['support']['T_mean'] - B['support']['T_mean']) / A['support']['T_mean']
    print(rows, 'max relative statistic difference %.2e, support T_mean %.2e' % (worst, sup))
    for p in problems:
        print('  problem:', p)
    ok = not problems and max(worst, sup) < 1e-6
    print('V10 (1e-6 relative):', 'PASS' if ok else 'not met' + (' (see problems)' if problems else ' -> use the |SMD| < 0.05 ensemble check'))


if __name__ == '__main__':
    if sys.argv[1] == '--compare':
        compare(sys.argv[2], sys.argv[3])
    else:
        Path(sys.argv[1]).write_text(json.dumps(cases(), indent=1, default=lambda x: None if x != x else float(x)))
        print('written', sys.argv[1])
