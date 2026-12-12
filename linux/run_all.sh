#!/bin/bash
cd /home/devrim/Desktop/srvt
source .venv/bin/activate
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "[$(date)] fig4 start"
python scripts/v6_fig4_series.py run 6 >> results/v6_fig4.log 2>&1
echo "[$(date)] fig4 done rc=$?; formal start"
python -m srvt.v6.pilot --arms YA-patched MY-fixed --modes + - --start 40 --n 1800 --jobs 8 --out results/v6_formal >> results/v6_formal.log 2>&1
echo "[$(date)] formal done rc=$?"
python scripts/v6_archive_check.py results/v6_formal
python scripts/v6_formal_summary.py results/v6_formal
echo "[$(date)] ALL DONE"
