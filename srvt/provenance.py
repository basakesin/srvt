"""Run provenance (spec Section 12: one file per simulation with parameters, seed, model, code and
specification version, specification hash, mesh ID, biological seed and observation seed)."""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC_FILE = ROOT / 'spec' / 'SRVT_v3.0.3_Frozen_Specification.md'


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def spec_hash():
    return sha256_file(SPEC_FILE)


MANIFEST_DIRS = ('srvt', 'third_party')


def source_manifest():
    """SHA-256 of every source file that a simulation imports (srvt/ and third_party/, *.py), as
    {relative path: hash}, plus the hash of the sorted list. Works without .git (zip copies)."""
    files = {}
    for d in MANIFEST_DIRS:
        for f in sorted((ROOT / d).rglob('*.py')):
            if '__pycache__' in f.parts:
                continue
            files[str(f.relative_to(ROOT)).replace('\\', '/')] = sha256_file(f)
    total = hashlib.sha256(json.dumps(sorted(files.items())).encode()).hexdigest()
    return total, files


def code_version():
    try:
        rev = subprocess.run(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', str(ROOT), 'status', '--porcelain', '--', 'srvt', 'third_party', 'scripts'],
                               capture_output=True, text=True).stdout.strip() != ''
        return rev + ('-dirty' if dirty else '') if rev else 'unversioned'
    except OSError:
        return 'unversioned'


def record(model, bio_seed, obs_seed=None, mesh_id=None, **extra):
    import numpy, scipy
    from . import SPEC_VERSION
    try:
        import numba
        nb = numba.__version__
    except ImportError:
        nb = None
    r = dict(model=model, spec_version=SPEC_VERSION, spec_sha256=spec_hash(), code_version=code_version(),
             source_manifest_sha256=extra.pop('source_manifest_sha256', None) or source_manifest()[0],
             mesh_id=mesh_id, bio_seed=bio_seed, obs_seed=obs_seed,
             platform=platform.platform(), machine=platform.machine(), python=sys.version.split()[0],
             numpy=numpy.__version__, scipy=scipy.__version__, numba=nb)
    r.update(extra)
    return r


def mesh_id(kind, h, seed, n_vertices, extra=''):
    """Stable mesh identifier: kind, mean edge, generator seed, vertex count and a short hash."""
    s = json.dumps([kind, round(float(h), 6), int(seed), int(n_vertices), extra])
    return '%s-h%.4f-s%d-n%d-%s' % (kind, h, seed, n_vertices, hashlib.sha1(s.encode()).hexdigest()[:8])
