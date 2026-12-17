@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || (echo Extract the complete repository first. & pause & exit /b 1)
py -3 -I -B -X utf8 -c "import sys;sys.exit(sys.version_info[:2] < (3,10))" >nul 2>nul
if errorlevel 1 goto python
py -3 -I -B -X utf8 verify.py
goto check
:python
python -I -B -X utf8 verify.py
:check
if errorlevel 1 goto fail
echo.
echo Optional full interval run requires WSL2 Ubuntu, Python 3.12, venv and g++.
echo It installs python-flint into a separate Linux environment if needed.
choice /C NY /N /M "Run the full interval check now? [N/Y] "
if errorlevel 3 goto fail
if errorlevel 2 goto full
goto done
:full
wsl.exe bash -lc "set -eu; cd research; python3 -m venv ~/schubart-v1-venv; source ~/schubart-v1-venv/bin/activate; python -m pip install --only-binary=:all: -r requirements.txt; python -B -u verify.py; python -B momenta.py"
if errorlevel 1 goto fail
:done
popd
pause
exit /b 0
:fail
echo Verification stopped. See VERIFY.md for requirements and troubleshooting.
popd
pause
exit /b 1
