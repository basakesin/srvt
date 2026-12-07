@echo off
rem usage: run_v6_formal.bat JOBS   (frozen: 1,800 runs per arm and astrocyte mode, indices 40-1839)
cd /d %~dp0\..
call .venv\Scripts\activate.bat
set NUMBA_NUM_THREADS=1
set OMP_NUM_THREADS=1
set JOBS=%1
if "%JOBS%"=="" set JOBS=8
powercfg /change standby-timeout-ac 0
python -m srvt.v6.pilot --arms YA-patched MY-fixed --modes + - --start 40 --n 1800 --jobs %JOBS% --out results\v6_formal >> results\v6_formal.log 2>&1
python scripts\v6_archive_check.py results\v6_formal
python scripts\v6_formal_summary.py results\v6_formal
pause
