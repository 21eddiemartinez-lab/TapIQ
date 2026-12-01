@echo off
setlocal
 title SilicaLab V0.8 - Local server
pushd "%~dp0" || goto failed
 echo Starting SilicaLab V0.8 from:
 echo %CD%
if not exist "%~dp0requirements.txt" goto missing
if not exist "%~dp0speciation.py" goto missing
if not exist "%~dp0extended_benchmark_summary.csv" goto missing
if not exist "%~dp0lab.py" goto missing
if not exist "%~dp0index.html" goto missing
if not exist ".venv_v08\Scripts\python.exe" (
  where py >nul 2>nul
  if errorlevel 1 (
    python -m venv .venv_v08
  ) else (
    py -3 -m venv .venv_v08
  )
  if errorlevel 1 goto failed
)
".venv_v08\Scripts\python.exe" -c "import numpy, scipy, openpyxl" >nul 2>nul
if errorlevel 1 (
  ".venv_v08\Scripts\python.exe" -m pip install -r "%~dp0requirements.txt"
  if errorlevel 1 goto failed
)
echo Opening V0.8 on a free local port. Keep this window open.
".venv_v08\Scripts\python.exe" "%~dp0lab.py" --port 0
if errorlevel 1 goto failed
popd
exit /b 0
:missing
echo ERROR: Application files are missing. Use Extract All on the ZIP and run this file from the extracted folder.
pause
popd
exit /b 1
:failed
echo ERROR: SilicaLab V0.8 could not start. See the error above.
echo Check Python 3.10+ and approved dependency installation access.
pause
exit /b 1
