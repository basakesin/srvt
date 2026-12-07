"""V6 developmental series (Fig. 4 set-up) and the blinded rating package (spec K1, K2).

Fig. 4 set-up of the authors' notebook: 1024 x 1024 cells, dx 0.1, support mask 500 cells, 20,000
steps, frames every 200 steps, single seed (random_seed_num = 6 for the authors' code). Arms:
YA-original, YA-patched, MY-fixed; astrocyte modes (+) and (-): six series.

Rating package (results/v6_fig4/rating/): one image per series with the authors' 12 panels (steps
600-7,800, 39% of the run; crop +-225 cells round the fovea) and the final frame, grayscale (vessels
black, astrocyte support light grey), file names are random codes. KEY_open_after_rating.json maps
codes to arm and mode; keep it away from the raters. rating_form.csv: the seven pre-specified
phenotypes (0 absent, 1 uncertain, 2 clear) and one exploratory item (implausible retrograde vessel
courses towards the disc), per rater.

Usage:  python scripts/v6_fig4_series.py run [jobs]     (simulations, about 1.7 GB RAM per YA run)
        python scripts/v6_fig4_series.py package        (images, key and form from finished runs)
"""
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
OUT = Path('results/v6_fig4'); RATE = OUT / 'rating'
L, MASK_R, STEPS, FRAMES = 1024, 500, 20000, 100          # 100 frames -> every 200 steps
YA_SEED = 6
ARMS = ('YA-original', 'YA-patched', 'MY-fixed')
PHENOTYPES = ['superior_temporal_arcade', 'inferior_temporal_arcade', 'radial_organisation_round_FAZ',
              'horizontal_nasal_orientation', 'vertical_temporal_orientation', 'transient_avascular_corridor',
              'developmental_notch']
EXPLORATORY = ['implausible_retrograde_courses_towards_disc']


def job(args):
    arm, mode = args
    from srvt import provenance
    name = '%s_%s' % (arm, 'plus' if mode == '+' else 'minus')
    if (OUT / (name + '.npz')).exists():
        return name, 'skipped'
    manifest = provenance.source_manifest()[0]
    t = time.time()
    if arm == 'MY-fixed':
        from srvt.v6 import my_fixed
        seed = [3_000_000, 4, 0 if mode == '+' else 1]
        o = my_fixed.run(my_fixed.Fig5Config(L=L, mask_r=MASK_R, steps=STEPS), mode, seed, frame_every=STEPS // FRAMES)
        cf, sf = o['cells_frames'], o['support_frames']
    else:
        from srvt.v6 import ya_arms
        seed = YA_SEED
        o = ya_arms.run_ya(arm, 0, 0 if mode == '+' else 1, simulationLength=STEPS, memory_frame=FRAMES, L=L,
                           mask_r=MASK_R, random_seed_num=YA_SEED)
        cf, sf = o['cells_frames'], o['support_frames']
    np.savez_compressed(OUT / (name + '.npz'), cells_frames=np.asarray(cf, np.uint8), support_frames=np.asarray(sf, np.uint8),
                        frame_every=STEPS // FRAMES)
    rec = provenance.record('V6-Fig4/' + arm, bio_seed=seed, source_manifest_sha256=manifest, arm=arm, astrocyte_mode=mode,
                            L=L, mask_r=MASK_R, steps=STEPS, frame_every=STEPS // FRAMES, seconds=time.time() - t)
    (OUT / (name + '.json')).write_text(json.dumps(rec, indent=1))
    return name, '%.0f s' % (time.time() - t)


def package(code_seed=20261130):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    RATE.mkdir(parents=True, exist_ok=True)
    names = ['%s_%s' % (a, m) for a in ARMS for m in ('plus', 'minus')]
    rng = np.random.default_rng(code_seed)
    codes = ['S%02d' % k for k in rng.permutation(np.arange(1, len(names) + 1))]
    key = {}
    c, h = L // 2, 225
    frames = (np.arange(1, 13) * FRAMES * 0.39 / 12).astype(int)            # the authors' Fig. 4 panels
    for name, code in zip(names, codes):
        z = np.load(OUT / (name + '.npz')); cf, sf = z['cells_frames'], z['support_frames']
        fig, ax = plt.subplots(3, 5, figsize=(10, 6.2))
        idx = list(frames) + [FRAMES]
        for k, a in enumerate(ax.ravel()):
            a.set_xticks([]); a.set_yticks([])
            if k >= len(idx):
                a.axis('off'); continue
            t = idx[k]; img = np.ones((2 * h, 2 * h))
            img[sf[t][c - h:c + h, c - h:c + h] > 0] = 0.82
            img[cf[t][c - h:c + h, c - h:c + h] > 0] = 0.0
            a.imshow(img, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
            a.set_title('%d' % (t * STEPS // FRAMES), fontsize=7, pad=2)
        fig.subplots_adjust(0.01, 0.01, 0.99, 0.95, 0.04, 0.12)
        for ext in ('png', 'tif'):
            fig.savefig(RATE / ('%s.%s' % (code, ext)), dpi=300, **({'pil_kwargs': {'compression': 'tiff_lzw'}} if ext == 'tif' else {}))
        plt.close(fig)
        key[code] = name
    (OUT / 'KEY_open_after_rating.json').write_text(json.dumps(dict(code_seed=code_seed, key=key), indent=1))
    with open(RATE / 'rating_form.csv', 'w', encoding='utf-8') as f:
        f.write('rater,series_code,' + ','.join(PHENOTYPES + EXPLORATORY) + ',comment\n')
        for code in sorted(key):
            f.write('R?,%s,%s,\n' % (code, ','.join([''] * (len(PHENOTYPES) + len(EXPLORATORY)))))
    (RATE / 'README_raters.txt').write_text(
        'Each image is one simulated developmental series: 12 panels from step 600 to 7,800 and the final '
        'frame (panel titles are model steps; 1 step = 0.21 h). Vessels black, astrocyte support light grey, '
        'fovea at the centre, optic disc to the right.\nScore each phenotype 0 = absent, 1 = uncertain, '
        '2 = clear, independently of the other rater. The last item is exploratory: vessel courses that run '
        'back towards the disc over a long distance and look biologically implausible (0 absent, 1 uncertain, '
        '2 clear).\n')
    print('rating package in', RATE, '; key in', OUT / 'KEY_open_after_rating.json')


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == 'run':
        import multiprocessing as mp
        jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        with mp.get_context('spawn').Pool(jobs, maxtasksperchild=1) as p:
            for n, msg in p.imap_unordered(job, [(a, m) for a in ARMS for m in '+-']):
                print(n, msg, flush=True)
        package()
    else:
        package()
