"""V6 per-run statistics, computed from raw vessel masks and tip trajectories (spec K2).

The orientation routines reproduce notebook 3_Fig5_FigS9_FigS10ab.ipynb on model output:
  crop25      5 x 5 FFT axial orientations in a square of half-side OD_point * SCOPE_RATIO round the
              FAZ (their angle-distribution method: 5-degree sectors, power 10, doubled-angle mean).
              SCOPE_RATIO is set by their OCTA images, which are not supplied; 1.0 is used here
              (pre-registered; their value is not known).
  strips      eight peri-FAZ trajectory-angle bins (distal/proximal temporal, proximal/distal nasal;
              distal/proximal superior, proximal/distal inferior), from tip-trajectory pieces of path
              length > 1 cell: their branch splitting, time_th 10, length_th 20, pickup_parts_byLength.
              An empty bin is NaN here (their array keeps 0).
  faz4        radial alignment cos^2 round the FAZ (superior, inferior, temporal, nasal; 24-cell boxes).
Growth and timing statistics are added (vessel area, branches, tips, support and vessel arrival).
Without OCTA references, orientation scores are measured against a template frozen from the
reference arm (YA-patched): see summary_scores().
"""
from __future__ import annotations

import numpy as np

SCOPE_RATIO = 1.0
CROP_N = 5
ANGLE_GAP = 5
STRIP_NAMES = ['distal_temporal', 'proximal_temporal', 'proximal_nasal', 'distal_nasal',
               'distal_superior', 'proximal_superior', 'proximal_inferior', 'distal_inferior']
FAZ4_NAMES = ['superior', 'inferior', 'temporal', 'nasal']
_sector_cache = {}


def _sectors(width):
    if width not in _sector_cache:
        half = width // 2
        re = np.arange(width) - half
        re, im = np.meshgrid(re, -re)
        cp = re + 1j * im
        mag = np.abs(cp); ang = np.angle(cp, deg=True)
        inr = (mag > 0) & (mag < width // 2)
        masks = [inr & (ang >= a) & (ang < a + ANGLE_GAP) for a in range(-180, 180, ANGLE_GAP)]
        _sector_cache[width] = masks
    return _sector_cache[width]


def fft_orientation(patch):
    """Their angle-distribution method. Returns (axial vessel angle in (0, pi], vector norm)."""
    spec = np.abs(np.fft.fftshift(np.fft.fft2(patch.astype(float))))
    with np.errstate(invalid='ignore'):
        adf = np.array([spec[m].mean() if m.any() else np.nan for m in _sectors(patch.shape[0])])
    A = adf[:len(adf) // 2].copy(); B = adf[len(adf) // 2:].copy()
    both = np.isnan(A) & np.isnan(B); A[both] = 0; B[both] = 0
    A[np.isnan(A)] = B[np.isnan(A)]; B[np.isnan(B)] = A[np.isnan(B)]
    dist = ((A + B) / 2) ** 10
    if np.sum(dist) == 0 or not np.any(patch):      # empty patch: no orientation (their code: 0)
        return np.nan, 0.0
    dist *= 1.0 / np.mean(dist)
    a = np.deg2rad(np.arange(0, 180, ANGLE_GAP))
    v = np.array([np.sum(dist * np.sin(2 * a)), np.sum(dist * np.cos(2 * a))])
    return float(np.arctan2(v[0], v[1]) / 2 + np.pi / 2), float(np.linalg.norm(v))


def crop25(cells, od_point=100):
    c = cells.shape[0] // 2; h = int(od_point * SCOPE_RATIO)
    img = cells[c - h:c + h, c - h:c + h]
    pp = img.shape[0] // CROP_N; rem = img.shape[0] % CROP_N
    s0 = int(img.shape[0] - rem // 2 - pp * CROP_N)
    ang = np.zeros((CROP_N, CROP_N)); nrm = np.zeros((CROP_N, CROP_N))
    for x in range(CROP_N):
        for y in range(CROP_N):
            ang[y, x], nrm[y, x] = fft_orientation(img[s0 + pp * y:s0 + pp * (y + 1), s0 + pp * x:s0 + pp * (x + 1)])
    return ang, nrm


def faz4(cells, faz_r=10, box=24):
    c = cells.shape[0] // 2
    boxes = [cells[c - faz_r - box:c - faz_r, c - box // 2:c + box // 2],
             cells[c + faz_r:c + faz_r + box, c - box // 2:c + box // 2],
             cells[c - box // 2:c + box // 2, c - faz_r - box:c - faz_r],
             cells[c - box // 2:c + box // 2, c + faz_r:c + faz_r + box]]
    out = []
    for n, b in enumerate(boxes):
        th, nr = fft_orientation(b)
        half = th - np.pi / 2                       # = arctan2(v)/2 in their code
        out.append(np.cos(half) ** 2 if n < 2 else np.cos(half + np.pi / 2) ** 2)
    return np.array(out)


# ------------------------------------------------------------------ trajectories
def records_from_ya(branches):
    """YA branch dicts (NaN-padded x, y, flag lists) -> (start, yx, flags)."""
    out = []
    for b in branches:
        x = np.asarray(b['x'], float); y = np.asarray(b['y'], float); f = np.asarray(b['flag'], int)
        ok = ~np.isnan(x)
        s = int(np.argmax(ok))
        out.append((s, np.c_[y[ok], x[ok]].astype(np.float32), f[ok].astype(np.int8)))
    return out


def _pickup_parts(br, length_th=1.0, length_min_th=0.5):
    """pickup_parts_byLength(br, 1, jump_index=1, length_min_th=0.5, overlap_flag=False)."""
    lp = np.hypot(np.diff(br[:, 0]), np.diff(br[:, 1]))
    cs_all = np.cumsum(lp); n = br.shape[0]; s = 0; out = []
    while True:
        cs = cs_all[s:].copy()
        if s > 0:
            cs -= cs_all[s - 1]
        hit = cs > length_th
        if not hit.any():
            if cs[-1] > length_min_th:
                out.append((s, n - 1))
            break
        last = int(np.flatnonzero(hit)[0] + s + 1)
        out.append((s, last))
        if last == n - 1:
            break
        s = last
        if s > n - 2:
            break
    return out


def segment_pieces(records, center=(256, 256), dist_th=150.0, time_th=10, length_th=20):
    """Their trajectory pipeline as an archivable table. Records are split at branch flags into
    segments; a segment is kept if it passes within dist_th of the centre, has >= time_th points
    and path length > length_th; it is cut into consecutive pieces of path length > 1 cell
    (pickup_parts_byLength, no overlap, last piece > 0.5). One row per piece, in path order:
    segment id, piece centroid (y, x), end-to-end displacement (dy, dx), path length."""
    cy, cx = center
    rows = []; sid = 0
    for start, yx, fl in records:
        cum = np.cumsum(fl)
        for k in range(int(cum[-1]) + 1):
            pos = yx[cum == k].astype(float)
            if pos.shape[0] == 0 or not np.any(np.hypot(pos[:, 1] - cx, pos[:, 0] - cy) < dist_th):
                continue
            if pos.shape[0] < time_th:
                continue
            steps = np.hypot(np.diff(pos[:, 0]), np.diff(pos[:, 1]))
            if np.sum(steps) <= length_th:
                continue
            for a, b in _pickup_parts(pos):
                seg = pos[a:b + 1]
                g = seg.mean(0); d = seg[-1] - seg[0]
                rows.append((sid, g[0], g[1], d[0], d[1], steps[a:b].sum()))
            sid += 1
    return np.array(rows, float).reshape(-1, 6)


def strips_from_pieces(P, center=(256, 256), od_point=100):
    cy, cx = center
    ci = int(od_point // 2 + 1)
    G = P[:, 1:3]
    ang = np.arctan2(P[:, 3], P[:, 4])
    ang = np.where(ang <= -np.pi / 2, ang + np.pi, ang); ang = np.where(ang > np.pi / 2, ang - np.pi, ang)
    A = np.abs(ang)
    res = np.full(8, np.nan); cnt = np.zeros(8, int)
    for n, vertical in enumerate([False, True]):
        if vertical:
            xs = np.arange(cx - ci // 2, cx + ci // 2 + ci, ci); ys = np.arange(cy - ci * 2, cy + ci * 2 + ci, ci)
        else:
            xs = np.arange(cx - ci * 2, cx + ci * 2 + ci, ci); ys = np.arange(cy - ci // 2, cy + ci // 2 + ci, ci)
        xi = np.digitize(G[:, 1], xs) - 1; yi = np.digitize(G[:, 0], ys) - 1
        ok = (xi >= 0) & (xi <= len(xs) - 2) & (yi >= 0) & (yi <= len(ys) - 2)
        z = (yi if vertical else xi)
        for k in range(4):
            sel = ok & (z == k)
            cnt[4 * n + k] = sel.sum()
            if sel.any():
                m = np.arctan2(np.mean(np.sin(A[sel])), np.mean(np.cos(A[sel])))
                res[4 * n + k] = m + np.pi if m < 0 else m
    return res, cnt


def strips(records, center=(256, 256), od_point=100, **kw):
    return strips_from_pieces(segment_pieces(records, center, **kw), center, od_point)


def retro_runs(P, disc=(256, 356), r_min=15.0):
    """Maximal runs of consecutive retrograde pieces within a segment. For each run: segment id,
    first and last piece row, path length and the net approach to the disc (distance from the disc
    at the start of the run minus distance at its end, from piece end points), in cells."""
    disc = np.asarray(disc, float)
    r = P[:, 1:3] - disc
    far = np.hypot(r[:, 0], r[:, 1]) >= r_min
    retro = (np.einsum('ij,ij->i', P[:, 3:5], r) < 0) & far
    out = []
    rows = np.arange(len(P))
    for sid in np.unique(P[:, 0]):
        idx = rows[P[:, 0] == sid]
        k = 0
        while k < len(idx):
            if not retro[idx[k]]:
                k += 1; continue
            j = k
            while j + 1 < len(idx) and retro[idx[j + 1]]:
                j += 1
            a, b = idx[k], idx[j]
            p0 = P[a, 1:3] - 0.5 * P[a, 3:5]; p1 = P[b, 1:3] + 0.5 * P[b, 3:5]
            out.append(dict(segment=int(sid), first=int(a), last=int(b), path_cells=float(P[a:b + 1, 5].sum()),
                            net_towards_disc_cells=float(np.hypot(*(p0 - disc)) - np.hypot(*(p1 - disc)))))
            k = j + 1
    return out


def retrograde_stats(P, disc=(256, 356), r_min=15.0, u_window=5.0):
    """Exploratory realism statistics (never gated): movement towards the disc and reversals.
    A piece is retrograde when its displacement points towards the disc centre (pieces within
    r_min cells of the disc are ignored). turn90: heading change > 90 deg between consecutive
    pieces of a segment. U-segment: angle > 150 deg between the mean direction of the first and of
    the last u_window cells of path in a segment of path length > 20 cells."""
    out = dict(explore_retro_piece_fraction=np.nan, explore_retro_path_fraction=np.nan,
               explore_retro_max_run_cells=np.nan, explore_retro_max_run_net_cells=np.nan,
               explore_retro_net_over_path_long_runs=np.nan, explore_turn90_fraction=np.nan,
               explore_u_segment_fraction=np.nan)
    if len(P) == 0:
        return out
    r = P[:, 1:3] - np.asarray(disc, float)
    far = np.hypot(r[:, 0], r[:, 1]) >= r_min
    retro = (np.einsum('ij,ij->i', P[:, 3:5], r) < 0) & far
    out['explore_retro_piece_fraction'] = float(retro[far].mean()) if far.any() else np.nan
    out['explore_retro_path_fraction'] = float(P[retro, 5].sum() / P[far, 5].sum()) if far.any() else np.nan
    turns = []; useg = []
    for sid in np.unique(P[:, 0]):
        q = P[:, 0] == sid
        L = P[q, 5]; D = P[q, 3:5]
        u = D / np.maximum(np.hypot(D[:, 0], D[:, 1]), 1e-12)[:, None]
        if len(u) > 1:
            turns.append(np.einsum('ij,ij->i', u[1:], u[:-1]) < 0)
        cl = np.cumsum(L)
        if cl[-1] > 20:
            a = D[cl <= u_window].sum(0) if (cl <= u_window).any() else D[0]
            b = D[cl >= cl[-1] - u_window].sum(0)
            c = np.dot(a, b) / max(np.hypot(*a) * np.hypot(*b), 1e-12)
            useg.append(c < np.cos(np.deg2rad(150)))
    runs = retro_runs(P, disc, r_min)
    best = max(runs, key=lambda r: r['path_cells']) if runs else None
    long_ = [r for r in runs if r['path_cells'] >= 10]
    out['explore_retro_max_run_net_cells'] = best['net_towards_disc_cells'] if best else 0.0
    out['explore_retro_net_over_path_long_runs'] = (float(sum(r['net_towards_disc_cells'] for r in long_) /
                                                         sum(r['path_cells'] for r in long_)) if long_ else np.nan)
    best = best['path_cells'] if best else 0.0
    out['explore_retro_max_run_cells'] = best
    out['explore_turn90_fraction'] = float(np.concatenate(turns).mean()) if turns else np.nan
    out['explore_u_segment_fraction'] = float(np.mean(useg)) if useg else np.nan
    return out


# ------------------------------------------------------------------ growth / timing
BAND = 10           # half-width (cells) of the horizontal band for extents and arrivals
ARRIVAL = 150       # cells from the fovea
REVISION = ('frame statistics every 100 steps: band +-%d cells, arrival = extent >= %d cells, '
            'linear interpolation between frames (2026-11-29b); trajectory piece table and exploratory '
            'retrograde statistics added (2026-11-30); net approach to the disc of retrograde runs '
            '(2026-11-30b)' % (BAND, ARRIVAL))


def ray_extent(frame, center, direction, disc, band=BAND):
    """Extent along the horizontal axis through the fovea: the farthest pixel within |dy| <= band
    of the 8-connected component containing the disc region, in cells from the fovea
    (direction +1 nasal, -1 temporal); 0 if that component does not reach the band."""
    from scipy.ndimage import label
    lab, _ = label(frame > 0, structure=np.ones((3, 3)))
    dy, dx = disc
    ids = np.unique(lab[dy - 12:dy + 13, dx - 12:dx + 13]); ids = ids[ids > 0]
    if ids.size == 0:
        return 0.0
    cy, cx = center
    sub = np.isin(lab[cy - band:cy + band + 1], ids)
    xs = np.flatnonzero(sub.any(0))
    d = (xs - cx) * direction
    d = d[d >= 0]
    return float(d.max()) if d.size else 0.0


def extent_series(frames, center, direction, disc):
    return np.array([ray_extent(f, center, direction, disc) for f in frames])


def arrival_step(series, fe, dist=ARRIVAL):
    """Step at which the extent series (one value per saved frame, frame k at step k*fe) first
    reaches dist cells, linearly interpolated between the two frames that bracket it (NaN if never)."""
    hit = np.flatnonzero(series >= dist)
    if hit.size == 0:
        return np.nan
    k = int(hit[0])
    if k == 0:
        return 0.0
    e0, e1 = series[k - 1], series[k]
    return float((k - 1 + (dist - e0) / (e1 - e0)) * fe)


def frame_statistics(cells, cf, sf, fe, c, dsc, return_series=False):
    """Statistics computed from saved frames (frame k = step k*fe)."""
    i10 = min(10000 // fe, len(cf) - 1)
    s = {}; ser = {}
    for nm, d in (('N', 1), ('T', -1)):
        ser['V_' + nm] = extent_series(cf, c, d, dsc)
        ser['A_' + nm] = extent_series(sf, c, d, dsc)
        s['V_%s_10k' % nm] = ser['V_' + nm][i10]
        s['V_%s_20k' % nm] = ray_extent(cells, c, d, dsc)
        s['A_%s_10k' % nm] = ser['A_' + nm][i10]
        s['tA_%s150' % nm] = arrival_step(ser['A_' + nm], fe)
        s['tV_%s150' % nm] = arrival_step(ser['V_' + nm], fe)
    return (s, ser) if return_series else s


def run_statistics(out):
    """Raw statistic vector of one run (dict name -> float)."""
    cells = out['cells']; c = tuple(int(v) for v in out['center']); fe = out['frame_every']
    dsc = tuple(int(v) for v in out['OD_center'])
    cf, sf = out['cells_frames'], out['support_frames']
    i10 = min(10000 // fe, len(cf) - 1)
    ang, nrm = crop25(cells)
    P = segment_pieces(out['records'], center=c)
    out['pieces'] = P
    st, cnt = strips_from_pieces(P, center=c)
    r4 = faz4(cells)
    s = {}
    for y in range(CROP_N):
        for x in range(CROP_N):
            s['crop_%d%d_angle' % (y, x)] = ang[y, x]
            s['crop_%d%d_norm' % (y, x)] = nrm[y, x]
    for k, nme in enumerate(STRIP_NAMES):
        s['strip_' + nme] = st[k]; s['strip_n_' + nme] = cnt[k]
    for k, nme in enumerate(FAZ4_NAMES):
        s['radial_' + nme] = r4[k]
    s['radial_mean'] = float(np.nanmean(r4)) if np.isfinite(r4).any() else np.nan
    s['vessel_area'] = float(cells.sum())
    s['vessel_area_10k'] = float(cf[i10].sum())
    s['branch_count'] = float(out['branch_count'])
    s['low_oxy_steps'] = float(out['low_oxy_steps'])
    s['n_records'] = float(len(out['records']))          # = branch_count + 10; reported, not gated
    s.update(retrograde_stats(P, disc=dsc))
    s['support_area_10k'] = float(sf[i10].sum())
    fs, ser = frame_statistics(cells, cf, sf, fe, c, dsc, return_series=True)
    s.update(fs)
    out['extent_series'] = ser
    return s


def axial_dev(a, ref):
    """Wrapped axial deviation in (-pi/2, pi/2]."""
    return 0.5 * np.angle(np.exp(2j * (np.asarray(a) - ref)))


def axial_mean(a, axis=0):
    return np.mod(0.5 * np.angle(np.nanmean(np.exp(2j * np.asarray(a)), axis=axis)), np.pi)


def circ_mean_half(a, axis=0):
    """Mean of angles in [0, pi/2] as in their strip averaging (not doubled)."""
    m = np.arctan2(np.nanmean(np.sin(a), axis=axis), np.nanmean(np.cos(a), axis=axis))
    return np.where(m < 0, m + np.pi, m)
