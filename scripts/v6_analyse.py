"""V6 pilot analysis: timing, templates, derived scores, fidelity, K3 impact, pilot TOST and the
runs per arm for 90% joint power (spec K4; statistics as in prereg/V6_K4_statistics.md).
Usage: python scripts/v6_analyse.py [pilot_dir] [out_json]
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt.v6 import stats as S, power as PW  # noqa: E402

PDIR = Path(sys.argv[1] if len(sys.argv) > 1 else 'results/v6_pilot')
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else 'results/v6_pilot_analysis.json')
ARMS = ['YA-original', 'YA-patched', 'MY-fixed']; MODES = ['+', '-']
CROPS = ['crop_%d%d' % (y, x) for y in range(5) for x in range(5) if not (y == 2 and x == 2)]
STRIPS = ['strip_' + n for n in S.STRIP_NAMES]
CRIT = ['G_orientation', 'V_verticality', 'radial_mean', 'vessel_area', 'branch_count', 'tV_T150']
REST = (['dev_' + c for c in CROPS] + ['dev_' + s for s in STRIPS] + ['radial_' + n for n in S.FAZ4_NAMES] +
        ['vessel_area_10k', 'V_N_10k', 'V_T_10k', 'V_N_20k', 'V_T_20k', 'A_N_10k', 'A_T_10k', 'support_area_10k',
         'tA_T150', 'tA_N150', 'tV_N150', 'low_oxy_steps', 'n_records'])

runs = {}
for f in sorted(glob.glob(str(PDIR / '*.json'))):
    r = json.load(open(f))
    runs.setdefault((r['arm'], r['astrocyte_mode']), []).append(r)


def raw(arm, mode, key):
    return np.array([np.nan if r['statistics'].get(key) is None else r['statistics'][key] for r in runs.get((arm, mode), [])], float)


def derived(mode):
    """Template from YA-patched (leave-one-out for its own runs); scores and deviations per arm."""
    ref_c = np.stack([raw('YA-patched', mode, c + '_angle') for c in CROPS], 1)
    ref_s = np.stack([raw('YA-patched', mode, s) for s in STRIPS], 1)
    out = {}
    for arm in ARMS:
        n = len(runs.get((arm, mode), []))
        if n == 0:
            continue
        ac = np.stack([raw(arm, mode, c + '_angle') for c in CROPS], 1)
        as_ = np.stack([raw(arm, mode, s) for s in STRIPS], 1)
        dc = np.zeros_like(ac); ds = np.zeros_like(as_)
        for i in range(n):
            keep = np.arange(len(ref_c)) != i if arm == 'YA-patched' else np.ones(len(ref_c), bool)
            tc = S.axial_mean(ref_c[keep], axis=0); ts = S.circ_mean_half(ref_s[keep], axis=0)
            dc[i] = S.axial_dev(ac[i], tc); ds[i] = as_[i] - ts
        d = {'G_orientation': np.nanmean(np.sin(dc) ** 2, 1), 'V_verticality': np.nanmean(np.sin(ds) ** 2, 1)}
        for k, c in enumerate(CROPS):
            d['dev_' + c] = dc[:, k]
        for k, s in enumerate(STRIPS):
            d['dev_' + s] = ds[:, k]
        for key in CRIT[2:] + REST:
            if key not in d:
                d[key] = raw(arm, mode, key)
        out[arm] = d
    return out


res = dict(n_runs={'%s %s' % k: len(v) for k, v in runs.items()})
# ---- timing
res['seconds_per_run'] = {'%s %s' % k: dict(mean=float(np.mean([r['seconds_total'] for r in v])),
                                            sd=float(np.std([r['seconds_total'] for r in v], ddof=1)) if len(v) > 1 else None)
                          for k, v in runs.items()}
res['k3_events_per_run'] = {m: [len(r['k3_events']) for r in runs.get(('YA-patched', m), [])] for m in MODES}
res['modes'] = {}
for mode in MODES:
    D = derived(mode)
    if 'YA-patched' not in D or 'MY-fixed' not in D:
        continue
    keys = CRIT + REST
    ref = D['YA-patched']
    sd_ref = np.array([np.nanstd(ref[k], ddof=1) for k in keys])
    nan_share = np.array([np.mean(~np.isfinite(ref[k])) for k in keys])
    use = (sd_ref > 0) & (nan_share <= 0.10)
    # C6 replacement rule (prereg): tV_T150 missing in > 10% of reference runs -> V_T_20k
    c6 = 'tV_T150'
    if nan_share[keys.index('tV_T150')] > 0.10:
        c6 = 'V_T_20k'
        use[keys.index('tV_T150')] = False
    crit = np.array([k in CRIT[:5] or k == c6 for k in keys])
    if c6 == 'V_T_20k':
        use[keys.index('V_T_20k')] = sd_ref[keys.index('V_T_20k')] > 0
    K = [k for k, u in zip(keys, use) if u]; critK = crit[use]
    X = np.stack([D['MY-fixed'][k] for k in K], 1); Y = np.stack([ref[k] for k in K], 1)
    # rows with NaN: impute column mean for the power simulation only (NaN share <= 10%)
    Xi = np.where(np.isfinite(X), X, np.nanmean(X, 0)); Yi = np.where(np.isfinite(Y), Y, np.nanmean(Y, 0))
    margin = PW.MARGIN_SD * sd_ref[use]
    pilot_tost = PW.tost(X, Y, margin)
    # fidelity: arm mean within the range of the 20 YA-original runs (published seeds)
    fid = {}
    for arm in ('YA-patched', 'MY-fixed'):
        inside = []
        for k in ['dev_' + c for c in CROPS] + ['dev_' + s for s in STRIPS] + ['radial_' + n for n in S.FAZ4_NAMES]:
            o = D['YA-original'][k]; m = np.nanmean(D[arm][k])
            inside.append(bool(np.nanmin(o) <= m <= np.nanmax(o)))
        fid[arm] = dict(regions=len(inside), inside=int(sum(inside)))
    # YA-original vs YA-patched (K3 impact, reference only)
    ko = PW.tost(np.stack([D['YA-original'][k] for k in K], 1), Y, margin)
    C = np.corrcoef(np.c_[Yi].T)
    off = np.abs(C[np.triu_indices_from(C, 1)])
    pw = {}
    for dsd in (0.0, 0.05):
        n_req, rows = PW.runs_for_power(Xi, Yi, critK, delta_sd=dsd, n_boot=150, n_sim=300, seed=11)
        pw['delta_%.2f_SD' % dsd] = dict(n_required=n_req, curve=rows)
    _, marg = PW.power(Xi, Yi, critK, 800, n_boot=150, n_sim=300, seed=12)
    template = dict(crop_axial_mean=dict(zip(CROPS, S.axial_mean(np.stack([raw('YA-patched', mode, c + '_angle') for c in CROPS], 1), axis=0).tolist())),
                    strip_mean=dict(zip(STRIPS, S.circ_mean_half(np.stack([raw('YA-patched', mode, s) for s in STRIPS], 1), axis=0).tolist())))
    res['modes'][mode] = dict(
        template_frozen=template,
        statistics=K, critical=[k for k, c in zip(K, critK) if c], c6_used=c6,
        dropped=[k for k, u in zip(keys, use) if not u],
        means={arm: {k: float(np.nanmean(D[arm][k])) for k in K} for arm in D},
        sd_ref=dict(zip(K, sd_ref[use].tolist())),
        sd_ratio_MY_over_ref=dict(zip(K, (np.nanstd(X, 0, ddof=1) / sd_ref[use]).tolist())),
        pilot_tost_MY_vs_patched=[dict(stat=k, **{a: (float(b) if not isinstance(b, str) else b) for a, b in t.items()})
                                  for k, t in zip(K, pilot_tost)],
        pilot_diff_sd_MY_vs_patched_abs_median=float(np.nanmedian([abs(t['diff_sd']) for t in pilot_tost])),
        original_vs_patched_diff_sd=dict(zip(K, [float(t['diff_sd']) for t in ko])),
        fidelity=fid, ref_abs_corr_median=float(np.median(off)), ref_abs_corr_p90=float(np.percentile(off, 90)),
        power=pw, marginal_pass_prob_at_800=dict(zip(K, marg.tolist())))
    print('mode %s: %d statistics (%d critical, C6=%s); dropped %s' % (mode, len(K), critK.sum(), c6, res['modes'][mode]['dropped']))
    print('  power:', {k: v['n_required'] for k, v in pw.items()}, pw['delta_0.00_SD']['curve'])
    print('  fidelity:', fid, ' |r| median %.2f' % res['modes'][mode]['ref_abs_corr_median'])
OUT.write_text(json.dumps(res, indent=1, default=float))
print(json.dumps(res['seconds_per_run'], indent=0))
