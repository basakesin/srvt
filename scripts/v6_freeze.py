"""Freeze the V6 formal analysis before any formal run: run count, index range, arms and modes, and
SHA-256 of the files that compute the decision (gate script, pre-registration, template, variance
calibration, statistics and power code) plus the specification. The formal gate refuses to decide
if any of these files differs. Usage: python scripts/v6_freeze.py   (writes results/v6_formal_freeze.json once)"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from srvt import provenance  # noqa: E402
FILES = ['scripts/v6_formal_summary.py', 'prereg/V6_K4_statistics.md', 'results/v6_template.json',
         'results/v6_varpilot_analysis.json', 'srvt/v6/stats.py', 'srvt/v6/power.py', 'srvt/v6/pilot.py']
OUT = Path('results/v6_formal_freeze.json')
if OUT.exists():
    sys.exit('freeze file exists; a new freeze needs an amendment')
root = provenance.ROOT
freeze = dict(frozen='2026-11-30', n_per_arm_and_mode=1800, start_index=40, arms=['YA-patched', 'MY-fixed'], modes=['+', '-'],
              spec_file=provenance.SPEC_FILE.name, spec_sha256=provenance.spec_hash(),
              source_manifest_sha256=provenance.source_manifest()[0],
              analysis_files={f: provenance.sha256_file(root / f) for f in FILES})
OUT.write_text(json.dumps(freeze, indent=1))
print(json.dumps(freeze, indent=1))
