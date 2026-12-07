@echo off
cd /d %~dp0\..
call .venv\Scripts\activate.bat
set NUMBA_NUM_THREADS=1
set OMP_NUM_THREADS=1
python scripts\v10_repro.py results\v10_windows.json
python scripts\v10_repro.py --compare results\v10_linux.json results\v10_windows.json
pause
