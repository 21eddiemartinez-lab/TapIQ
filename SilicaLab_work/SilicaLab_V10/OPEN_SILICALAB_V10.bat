@echo off
setlocal
title SilicaLab V0.10 - Local numerical laboratory
pushd "%~dp0" || exit /b 1
if not exist "lab.py" goto missing
if not exist "assay.html" goto missing
if not exist "fate.html" goto missing
if exist ".venv\Scripts\python.exe" goto run
if defined SILICALAB_PYTHON (
  "%SILICALAB_PYTHON%" -m venv .venv
) else (
  py -3 -m venv .venv
)
if not exist ".venv\Scripts\python.exe" python -m venv .venv
if not exist ".venv\Scripts\python.exe" goto failed
:run
".venv\Scripts\python.exe" -c "import numpy, scipy, openpyxl" >nul 2>nul
if errorlevel 1 (
  ".venv\Scripts\python.exe" -m pip install -r requirements.txt
  if errorlevel 1 goto failed
)
echo Starting SilicaLab V0.10 on an available local port.
echo Keep this window open. Close it to stop the server.
".venv\Scripts\python.exe" lab.py --port 0
if errorlevel 1 goto failed
popd
exit /b 0
:missing
echo Extract the complete ZIP before starting SilicaLab.
goto failed
:failed
echo Startup failed. Check the error above and your approved Python installation.
echo You can set SILICALAB_PYTHON to the full path of an approved Python executable.
pause
popd
exit /b 1
