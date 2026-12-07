@echo off
cd /d %~dp0\..
call .venv\Scripts\activate.bat
set NUMBA_NUM_THREADS=1
set OMP_NUM_THREADS=1
python scripts\v6_benchmark.py 4 6 8 10
pause
