"""Mini V6 comparison on the Mac: same scoring as scripts/v6_formal_summary.py (frozen template,
frozen statistic list, critical set and margins), but for a small, non-formal index range.
Not a gate decision: with few runs per arm, equivalence (TOST) is expected to be mostly
'inconclusive'. Usage: python scripts/v6_mini_compare.py . results/v6_mac_mini 5000 20 results/v6_mac_mini_analysis.json"""
import glob, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1]).resolve(); sys.path.insert(0, str(ROOT))
from srvt import provenance  # noqa: E402
from srvt.v6 import stats as S, power as PW  # noqa: E402
from srvt.v6.pilot import expected_seed  # noqa: E402

FDIR, START, N, OUT = Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), Path(sys.argv[5])
T = json.load(open(ROOT / 'results/v6_template.json'))
VA = json.load(open(ROOT / 'results/v6_varpilot_analysis.json'))
ARMS, MODES, STEPS = ['YA-patched', 'MY-fixed'], ['+', '-'], 20000

runs = [json.load(open(f)) for f in sorted(glob.glob(str(FDIR / '*.json')))]
seen = {(r['arm'], r['astrocyte_mode'], r['index']): r for r in runs}
problems = []; spec_diff = []
for arm in ARMS:
    for m in MODES:
        for i in range(START, START + N):
            r = seen.get((arm, m, i))
            if r is None:
                problems.append('missing %s %s %d' % (arm, m, i)); continue
            if r['bio_seed'] != expected_seed(arm, m, i):
                problems.append('unexpected seed %s %s %d' % (arm, m, i))
            if r['spec_sha256'] != provenance.spec_hash():
                spec_diff.append((arm, m, i))
            if r['steps'] != STEPS:
                problems.append('steps %s %s %d' % (arm, m, i))

report = dict(folder=str(FDIR), start=START, n=N, problems=problems,
              runs_with_other_spec_hash=len(spec_diff),
              platform=runs[0].get('platform') if runs else None, modes={})
if not problems:
    for m in MODES:
        M = VA['modes'][m]; t = T[m]

        def vec(arm):
            rows = []; cens = 0; secs = []
            for i in range(START, START + N):
                r = seen[(arm, m, i)]; st = r['statistics']
                secs.append(r.get('seconds_total', np.nan))
                g = lambda k: np.nan if st.get(k) is None else st[k]
                dc = {c: float(S.axial_dev(g(c + '_angle'), tv)) for c, tv in t['crop_axial_mean'].items()}
                ds = {s: g(s) - tv for s, tv in t['strip_mean'].items()}
                d = {'G_orientation': np.nanmean(np.sin(list(dc.values())) ** 2),
                     'V_verticality': np.nanmean(np.sin(list(ds.values())) ** 2)}
                d.update({'dev_' + c: v for c, v in dc.items()}); d.update({'dev_' + s: v for s, v in ds.items()})
                v = g('tV_T150')
                if not np.isfinite(v):
                    cens += 1; v = STEPS
                d['tV_T150'] = v
                rows.append([d[k] if k in d else g(k) for k in M['statistics']])
            return np.array(rows, float), cens / N, float(np.nanmean(secs))
        (X, cx, sx), (Y, cy, sy) = vec('MY-fixed'), vec('YA-patched')
        crit = [k in M['critical'] for k in M['statistics']]
        t_ = PW.tost(X, Y, np.array([PW.MARGIN_SD * M['sd_ref'][k] for k in M['statistics']]))
        dec = [r['decision'] for r in t_]
        crit_rows = {}
        for k, r, c, j in zip(M['statistics'], t_, crit, range(len(crit))):
            if c:
                sd = M['sd_ref'][k]
                crit_rows[k] = dict(MY_mean=float(np.nanmean(X[:, j])), YA_mean=float(np.nanmean(Y[:, j])),
                                    diff_in_refSD=float(r['diff'] / sd) if sd else None,
                                    ci90_in_refSD=[float(r['lo'] / sd), float(r['hi'] / sd)] if sd else None,
                                    margin_in_refSD=PW.MARGIN_SD, decision=r['decision'])
        report['modes'][m] = dict(critical=crit_rows, censored_share=dict(MY=cx, YA=cy), mean_seconds=dict(MY=sx, YA=sy),
                                  counts={d: dec.count(d) for d in set(dec)},
                                  non_equivalent=[k for k, d in zip(M['statistics'], dec) if d == 'non-equivalent'])
OUT.write_text(json.dumps(report, indent=1, default=float))
print(json.dumps(report, indent=1, default=float)[:6000])
