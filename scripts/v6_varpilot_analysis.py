"""V6 variance-pilot analysis (prereg change log c).

1. Template: frozen from the 20 YA-patched runs of the first pilot (indices 0-19) per mode ->
   results/v6_template.json (written once, never overwritten).
2. Variance pilot (indices 20-39): YA-patched and MY-fixed scored against the frozen template,
   identically. SD_ref = YA-patched SD. Critical statistics are never dropped: a critical statistic
   that cannot be computed makes the mode "not evaluable".
3. Joint power over both modes for 0 and 0.05 SD true differences -> runs per arm and mode.
4. Replay check: MY-replay vs YA-patched hashes (final mask, all 100-step mask and support frames,
   piece table) for every index and mode.
5. Exploratory retrograde statistics, per arm and mode (never gated).
Usage: python scripts/v6_varpilot_analysis.py
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt.v6 import stats as S, power as PW  # noqa: E402

PILOT, VAR = Path('results/v6_pilot'), Path('results/v6_varpilot')
TEMPLATE, OUT = Path('results/v6_template.json'), Path('results/v6_varpilot_analysis.json')
MODES = ['+', '-']; STEPS = 20000
CROPS = ['crop_%d%d' % (y, x) for y in range(5) for x in range(5) if not (y == 2 and x == 2)]
STRIPS = ['strip_' + n for n in S.STRIP_NAMES]
CRIT = ['G_orientation', 'V_verticality', 'radial_mean', 'vessel_area', 'branch_count', 'tV_T150']
REST = (['dev_' + c for c in CROPS] + ['dev_' + s for s in STRIPS] + ['radial_' + n for n in S.FAZ4_NAMES] +
        ['vessel_area_10k', 'V_N_10k', 'V_T_10k', 'V_N_20k', 'V_T_20k', 'A_N_10k', 'A_T_10k', 'support_area_10k',
         'tA_T150', 'tA_N150', 'tV_N150', 'low_oxy_steps'])
EXPLORE = ['explore_retro_piece_fraction', 'explore_retro_path_fraction', 'explore_retro_max_run_cells',
           'explore_retro_max_run_net_cells', 'explore_retro_net_over_path_long_runs',
           'explore_turn90_fraction', 'explore_u_segment_fraction']


def load(folder):
    runs = {}
    for f in sorted(glob.glob(str(folder / '*.json'))):
        r = json.load(open(f)); runs.setdefault((r['arm'], r['astrocyte_mode']), []).append(r)
    return runs


def _explore_from_pieces(r, folder):
    """Exploratory statistics recomputed from the archived piece table (current definitions)."""
    z = np.load(folder / ('%s_%s_%03d.npz' % (r['arm'], 'plus' if r['astrocyte_mode'] == '+' else 'minus', r['index'])))
    return S.retrograde_stats(z['pieces'])


def col(rs, key):
    return np.array([np.nan if r['statistics'].get(key) is None else r['statistics'][key] for r in rs], float)


pilot = load(PILOT); var = load(VAR)
for rs in var.values():
    for r in rs:
        r['statistics'].update({k: (None if not np.isfinite(v) else float(v)) for k, v in _explore_from_pieces(r, VAR).items()})
# ---------------------------------------------------------------- 1. frozen template
if not TEMPLATE.exists():
    T = {}
    for m in MODES:
        rs = pilot[('YA-patched', m)]
        assert sorted(r['index'] for r in rs) == list(range(20))
        T[m] = dict(crop_axial_mean=dict(zip(CROPS, S.axial_mean(np.stack([col(rs, c + '_angle') for c in CROPS], 1), axis=0).tolist())),
                    strip_mean=dict(zip(STRIPS, S.circ_mean_half(np.stack([col(rs, s) for s in STRIPS], 1), axis=0).tolist())),
                    source='YA-patched pilot indices 0-19 (seeds 705-724)')
    TEMPLATE.write_text(json.dumps(T, indent=1))
T = json.load(open(TEMPLATE))


def derive(rs, mode):
    t = T[mode]
    ac = np.stack([col(rs, c + '_angle') for c in CROPS], 1); as_ = np.stack([col(rs, s) for s in STRIPS], 1)
    dc = S.axial_dev(ac, np.array([t['crop_axial_mean'][c] for c in CROPS])[None, :])
    ds = as_ - np.array([t['strip_mean'][s] for s in STRIPS])[None, :]
    d = {'G_orientation': np.nanmean(np.sin(dc) ** 2, 1), 'V_verticality': np.nanmean(np.sin(ds) ** 2, 1)}
    d.update({'dev_' + c: dc[:, k] for k, c in enumerate(CROPS)}); d.update({'dev_' + s: ds[:, k] for k, s in enumerate(STRIPS)})
    for k in CRIT[2:] + REST + EXPLORE:
        if k not in d:
            d[k] = col(rs, k)
    cens = ~np.isfinite(d['tV_T150'])
    d['tV_T150'] = np.where(cens, STEPS, d['tV_T150'])                    # administrative censoring (rule 5)
    d['_tV_T150_censored'] = cens
    return d


res = dict(template=str(TEMPLATE), n_runs={'%s %s' % k: len(v) for k, v in var.items()})
res['seconds_per_run'] = {'%s %s' % k: float(np.mean([r['seconds_total'] for r in v])) for k, v in var.items()}
groups = {}; modes_out = {}
for m in MODES:
    ref = derive(var[('YA-patched', m)], m); tst = derive(var[('MY-fixed', m)], m)
    keys = CRIT + REST
    sd = np.array([np.nanstd(ref[k], ddof=1) for k in keys])
    miss = np.array([max(np.mean(~np.isfinite(ref[k])), np.mean(~np.isfinite(tst[k]))) for k in keys])
    cens = max(ref['_tV_T150_censored'].mean(), tst['_tV_T150_censored'].mean())
    crit = np.array([k in CRIT for k in keys])
    bad = (sd <= 0) | (miss > 0.05)
    if cens > 0.05:
        bad[keys.index('tV_T150')] = True
    not_eval = [k for k, b, c in zip(keys, bad, crit) if b and c]
    use = ~bad
    K = [k for k, u in zip(keys, use) if u]
    X = np.stack([tst[k] for k in K], 1); Y = np.stack([ref[k] for k in K], 1)
    Xi = np.where(np.isfinite(X), X, np.nanmean(X, 0)); Yi = np.where(np.isfinite(Y), Y, np.nanmean(Y, 0))
    sdu = sd[use]
    t = PW.tost(X, Y, PW.MARGIN_SD * sdu)
    groups[m] = (Xi, Yi, crit[use], sdu)
    off = np.abs(np.corrcoef(Yi.T)[np.triu_indices(len(K), 1)])
    # fidelity: arm means inside the range of the 20 YA-original runs (first pilot), same template
    orig = derive(pilot[('YA-original', m)], m)
    fid = {}
    for arm, D in (('YA-patched', ref), ('MY-fixed', tst)):
        regs = ['dev_' + c for c in CROPS] + ['dev_' + s for s in STRIPS] + ['radial_' + n for n in S.FAZ4_NAMES]
        fid[arm] = int(sum(np.nanmin(orig[k]) <= np.nanmean(D[k]) <= np.nanmax(orig[k]) for k in regs)), len(regs)
    modes_out[m] = dict(statistics=K, critical=[k for k in K if k in CRIT], not_evaluable_critical=not_eval,
                        dropped_noncritical=[k for k, b, c in zip(keys, bad, crit) if b and not c],
                        tV_T150_censored_share=float(cens), sd_ref=dict(zip(K, sdu.tolist())),
                        sd_ratio_MY_over_ref=dict(zip(K, (np.nanstd(X, 0, ddof=1) / sdu).tolist())),
                        means={'YA-patched': {k: float(np.nanmean(ref[k])) for k in K + EXPLORE},
                               'MY-fixed': {k: float(np.nanmean(tst[k])) for k in K + EXPLORE}},
                        pilot_tost=[dict(stat=k, **{a: (b if isinstance(b, str) else float(b)) for a, b in r.items()}) for k, r in zip(K, t)],
                        decisions={d: int(sum(r['decision'] == d for r in t)) for d in ('pass', 'inconclusive', 'non-equivalent')},
                        fidelity_inside_YA_original_range=fid,
                        ref_abs_corr_median=float(np.median(off)), ref_abs_corr_p90=float(np.percentile(off, 90)),
                        explore={arm: {k: [float(np.nanmean(D[k])), float(np.nanstd(D[k], ddof=1))] for k in EXPLORE}
                                 for arm, D in (('YA-patched', ref), ('MY-fixed', tst))})
res['modes'] = modes_out
# ---------------------------------------------------------------- 3. joint power
if any(modes_out[m]['not_evaluable_critical'] for m in MODES):
    res['power'] = 'not computed: a critical statistic is not evaluable'
else:
    pw = {}
    for dsd in (0.0, 0.05):
        curve = []
        for n in (900, 1000, 1100, 1200, 1400, 1600, 1800, 2000, 2200):
            j, e = PW.joint_power([groups[m] for m in MODES], n, delta_sd=dsd, n_boot=150, n_sim=300, seed=7)
            curve.append(dict(n=n, joint=float(j), plus=float(e[0]), minus=float(e[1])))
        pw['delta_%.2f_SD' % dsd] = dict(n_required=next((c['n'] for c in curve if c['joint'] >= 0.9), None), curve=curve)
    res['power'] = pw
# ---------------------------------------------------------------- 4. replay hashes
rep = {}
for m in MODES:
    ya = {r['index']: r for r in var.get(('YA-patched', m), [])}; my = {r['index']: r for r in var.get(('MY-replay', m), [])}
    idx = sorted(set(ya) & set(my))
    rep[m] = dict(n=len(idx), all_equal={h: int(sum(ya[i]['hashes'][h] == my[i]['hashes'][h] for i in idx)) for h in ya[idx[0]]['hashes']} if idx else {},
                  stats_equal=int(sum(ya[i]['statistics'] == my[i]['statistics'] for i in idx)))
res['replay'] = rep
# cross-mode dependence of the YA-patched variance-pilot runs (same seed in both modes)
cm = {}
for k in CRIT:
    a = {r['index']: r['statistics'].get(k) for r in var[('YA-patched', '+')]}
    b = {r['index']: r['statistics'].get(k) for r in var[('YA-patched', '-')]}
    ii = [i for i in a if a[i] is not None and b.get(i) is not None]
    cm[k] = float(np.corrcoef([a[i] for i in ii], [b[i] for i in ii])[0, 1]) if len(ii) > 2 else None
res['ya_cross_mode_corr_same_seed'] = cm
OUT.write_text(json.dumps(res, indent=1, default=float))
for m in MODES:
    M = modes_out[m]
    print('mode %s: %d stats, critical %s, not evaluable %s, dropped %s, decisions %s, fidelity %s' % (
        m, len(M['statistics']), M['critical'], M['not_evaluable_critical'], M['dropped_noncritical'], M['decisions'],
        M['fidelity_inside_YA_original_range']))
print('power:', json.dumps(res['power'])[:1500])
print('replay:', rep)
print('YA cross-mode correlation (same seed):', {k: round(v, 2) for k, v in cm.items() if v is not None})
