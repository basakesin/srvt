"""V6 formal K4 gate: MY-fixed vs YA-patched, both astrocyte modes, with the template, statistic
list, critical set and margins frozen before the formal runs (results/v6_template.json,
results/v6_varpilot_analysis.json).

Integrity checks run first; any failure stops the gate with "incomplete" (no decision):
every expected (arm, mode, index) present exactly once, no duplicate seeds within an arm and mode,
seeds as expected, specification hash equal to the frozen file, one code version and one statistics
revision and one source manifest (SHA-256 of srvt/ and third_party/, equal to this copy) across
runs, 20,000 steps in every run. C6 censoring is counted before censored runs get 20,000. V6 passes only if both modes pass.
Run count, index range and the analysis files are read from results/v6_formal_freeze.json and
checked by SHA-256; no decision is made before all 1,800 runs per arm and mode are present.
Usage: python scripts/v6_formal_summary.py [results/v6_formal]
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt import provenance  # noqa: E402
from srvt.v6 import stats as S, power as PW  # noqa: E402
from srvt.v6.pilot import expected_seed  # noqa: E402

FZ = json.load(open('results/v6_formal_freeze.json'))
FDIR = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('results/v6_formal')
START, N = FZ['start_index'], FZ['n_per_arm_and_mode']          # frozen; not taken from the command line
T = json.load(open('results/v6_template.json')); VA = json.load(open('results/v6_varpilot_analysis.json'))
ARMS, MODES, STEPS = ['YA-patched', 'MY-fixed'], ['+', '-'], 20000

runs = [json.load(open(f)) for f in sorted(glob.glob(str(FDIR / '*.json')))]
problems = []
ROOT = provenance.ROOT
for f, h in FZ['analysis_files'].items():
    if provenance.sha256_file(ROOT / f) != h:
        problems.append('frozen analysis file changed: %s' % f)
if provenance.spec_hash() != FZ['spec_sha256']:
    problems.append('specification differs from the frozen one')
if provenance.source_manifest()[0] != FZ['source_manifest_sha256']:
    problems.append('simulation source differs from the frozen manifest')
seen = {}
for r in runs:
    key = (r['arm'], r['astrocyte_mode'], r['index'])
    if key in seen:
        problems.append('duplicate run %s' % (key,))
    seen[key] = r
for arm in ARMS:
    for m in MODES:
        idx = [i for (a, mm, i) in seen if a == arm and mm == m]
        missing = sorted(set(range(START, START + N)) - set(idx))
        if missing:
            problems.append('%s %s: %d missing indices, first %s' % (arm, m, len(missing), missing[:5]))
        seeds = [json.dumps(seen[(arm, m, i)]['bio_seed']) for i in idx]
        if len(seeds) != len(set(seeds)):
            problems.append('%s %s: duplicate seeds' % (arm, m))
for (a, m, i), r in seen.items():
    if r['bio_seed'] != expected_seed(a, m, i):
        problems.append('%s %s %d: unexpected seed' % (a, m, i))
    if r['steps'] != STEPS:
        problems.append('%s %s %d: steps %s' % (a, m, i, r['steps']))
    if r['spec_sha256'] != provenance.spec_hash():
        problems.append('%s %s %d: specification hash differs' % (a, m, i))
for field in ('source_manifest_sha256', 'statistics_revision'):
    vals = {r.get(field) for r in runs}
    if len(vals) != 1:
        problems.append('%s not unique: %s' % (field, sorted(map(str, vals))))
if {r.get('source_manifest_sha256') for r in runs} != {provenance.source_manifest()[0]}:
    problems.append('runs were not made with the source files of this copy (manifest differs)')

report = dict(folder=str(FDIR), start=START, n=N, integrity_problems=problems)
if problems:
    report['V6'] = 'incomplete: integrity checks failed, no gate decision'
else:
    CROPS = [k[4:] for k in VA['modes']['+']['statistics'] if k.startswith('dev_crop')]
    STR = [k[4:] for k in VA['modes']['+']['statistics'] if k.startswith('dev_strip')]
    report['modes'] = {}
    for m in MODES:
        M = VA['modes'][m]; t = T[m]
        if M['not_evaluable_critical']:
            report['modes'][m] = dict(result='not evaluable', critical=M['not_evaluable_critical']); continue

        def vec(arm):
            rows = []; cens = 0
            for i in range(START, START + N):
                st = seen[(arm, m, i)]['statistics']
                g = lambda k: np.nan if st.get(k) is None else st[k]
                dc = {c: float(S.axial_dev(g(c + '_angle'), tv)) for c, tv in t['crop_axial_mean'].items()}
                ds = {s: g(s) - tv for s, tv in t['strip_mean'].items()}
                d = {'G_orientation': np.nanmean(np.sin(list(dc.values())) ** 2),
                     'V_verticality': np.nanmean(np.sin(list(ds.values())) ** 2)}
                d.update({'dev_' + c: v for c, v in dc.items()}); d.update({'dev_' + s: v for s, v in ds.items()})
                v = g('tV_T150')
                if not np.isfinite(v):                         # censored: counted BEFORE the value is set
                    cens += 1; v = STEPS
                d['tV_T150'] = v
                rows.append([d[k] if k in d else g(k) for k in M['statistics']])
            return np.array(rows, float), cens / N
        (X, cx), (Y, cy) = vec('MY-fixed'), vec('YA-patched')
        crit = [k in M['critical'] for k in M['statistics']]
        miss = [k for j, (k, c) in enumerate(zip(M['statistics'], crit)) if c and
                max(np.mean(~np.isfinite(X[:, j])), np.mean(~np.isfinite(Y[:, j]))) > 0.05]
        if max(cx, cy) > 0.05:
            miss.append('tV_T150 (censored %.1f%% / %.1f%%)' % (100 * cx, 100 * cy))
        t_ = PW.tost(X, Y, np.array([PW.MARGIN_SD * M['sd_ref'][k] for k in M['statistics']]))
        dec = [r['decision'] for r in t_]
        res = 'not evaluable' if miss else ('pass' if PW.joint_pass(dec, crit) else 'fail')
        report['modes'][m] = dict(result=res, critical_missing=miss, tV_T150_censored_share=dict(MY=cx, YA=cy),
                                  critical={k: r for k, r, c in zip(M['statistics'], t_, crit) if c},
                                  rest_pass_share=float(np.mean([d == 'pass' for d, c in zip(dec, crit) if not c])),
                                  inconclusive=[k for k, d in zip(M['statistics'], dec) if d == 'inconclusive'],
                                  non_equivalent=[k for k, d in zip(M['statistics'], dec) if d == 'non-equivalent'],
                                  all=[dict(stat=k, **r) for k, r in zip(M['statistics'], t_)])
    rs = [report['modes'][m]['result'] for m in MODES]
    report['V6'] = 'pass' if all(r == 'pass' for r in rs) else ('not evaluable' if 'not evaluable' in rs else 'fail')
Path(FDIR.parent / 'v6_formal_gate.json').write_text(json.dumps(report, indent=1, default=float))
print('V6 gate:', report['V6'])
for p in problems[:20]:
    print('  ', p)
for m, r in report.get('modes', {}).items():
    print('mode %s: %s  rest pass %.3f  non-equivalent %s' % (m, r['result'], r.get('rest_pass_share', np.nan), r.get('non_equivalent')))
