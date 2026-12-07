@echo off
setlocal
cd /d %~dp0\..
rem ---- find Python 3.13: py launcher, then PATH, then the default per-user install folder
set "PY="
rem optional: setup_env.bat "C:\full\path\to\python.exe"   (a Python 3.13 found elsewhere, e.g. a conda env)
if not "%~1"=="" set "PY=%~1"
if defined PY goto :found
where py >nul 2>nul && py -3.13 -c "import sys" >nul 2>nul && set "PY=py -3.13"
if not defined PY (
  where python >nul 2>nul && python -c "import sys; sys.exit(0 if sys.version_info[:2]==(3,13) else 1)" >nul 2>nul && set "PY=python"
)
if not defined PY if exist "%LocalAppData%\Programs\Python\Python313\python.exe" set "PY=%LocalAppData%\Programs\Python\Python313\python.exe"
if not defined PY if exist "%ProgramFiles%\Python313\python.exe" set "PY=%ProgramFiles%\Python313\python.exe"
if not defined PY (
  echo.
  echo Python 3.13 bulunamadi. Kurulum icin windows\README_WINDOWS.md, "Python kurulumu".
  echo Python 3.13 not found. See windows\README_WINDOWS.md, "Python kurulumu".
  pause
  exit /b 1
)
:found
"%PY%" -c "import sys; sys.exit(0 if sys.version_info[:2]==(3,13) else 1)" 2>nul || %PY% -c "import sys; sys.exit(0 if sys.version_info[:2]==(3,13) else 1)" 2>nul || (echo Bu Python 3.13 degil / not Python 3.13: %PY% & pause & exit /b 1)
echo Python: %PY%
if not exist .venv\Scripts\python.exe (
  "%PY%" -m venv .venv 2>nul || %PY% -m venv .venv
)
if not exist .venv\Scripts\python.exe (
  echo Sanal ortam olusturulamadi / could not create .venv
  pause
  exit /b 1
)
.venv\Scripts\python.exe -m pip install --upgrade pip || goto :fail
.venv\Scripts\python.exe -m pip install -r requirements-lock.txt || goto :fail
.venv\Scripts\python.exe -m pytest -q || goto :fail
echo.
echo KURULUM TAMAM / SETUP OK
pause
exit /b 0
:fail
echo.
echo HATA: yukaridaki mesaji kopyalayip gonderin / ERROR: send the message above
pause
exit /b 1
