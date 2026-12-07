@echo off
rem V6 developmental series (Fig. 4 set-up, 1024^2) and the blinded rating package; about 1.7 GB RAM per run
cd /d %~dp0\..
call .venv\Scripts\activate.bat
set NUMBA_NUM_THREADS=1
set OMP_NUM_THREADS=1
python scripts\v6_fig4_series.py run 6 >> results\v6_fig4.log 2>&1
pause
