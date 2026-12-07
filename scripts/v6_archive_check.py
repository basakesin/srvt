"""Raw-archive check for a V6 run folder: every json has its npz, every npz opens, carries the
expected arrays, and its final mask and piece table reproduce the SHA-256 recorded in the json.
Usage: python scripts/v6_archive_check.py results/v6_formal"""
import glob, hashlib, json, sys
from pathlib import Path
import numpy as np

KEYS = ['cells', 'cells_frames', 'support_frames', 'pieces', 'extent_V_N', 'extent_V_T', 'extent_A_N', 'extent_A_T']
d = Path(sys.argv[1]); bad = []; n = 0
sha = lambda a: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
for j in sorted(glob.glob(str(d / '*.json'))):
    n += 1; z = Path(j[:-5] + '.npz')
    try:
        r = json.load(open(j))
        if not z.exists():
            bad.append((z.name, 'missing npz')); continue
        with np.load(z) as f:
            miss = [k for k in KEYS if k not in f.files]
            if miss:
                bad.append((z.name, 'missing arrays %s' % miss)); continue
            if sha(f['cells'].astype(np.uint8)) != r['hashes']['cells']:
                bad.append((z.name, 'final mask hash differs'))
            if sha(np.round(f['pieces'], 4)) != r['hashes']['pieces_rounded_1e4']:
                bad.append((z.name, 'piece table hash differs'))
            if f['cells_frames'].shape[0] != r['steps'] // 500 + 1:
                bad.append((z.name, 'frame count %d' % f['cells_frames'].shape[0]))
    except Exception as e:  # unreadable or truncated file
        bad.append((Path(j).name, 'unreadable: %r' % e))
print('%d runs checked, %d problems' % (n, len(bad)))
for b in bad[:30]:
    print('  ', *b)
Path(d.parent / (d.name + '_archive_check.json')).write_text(json.dumps(dict(runs=n, problems=bad), indent=1))
sys.exit(1 if bad else 0)
