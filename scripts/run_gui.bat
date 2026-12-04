@echo off
setlocal
cd /d "%~dp0.."
set "PYTHONPATH=%CD%\src;%PYTHONPATH%"
if exist ".venv\Scripts\python.exe" (
  ".venv\Scripts\python.exe" -m minitcad.gui.app %*
) else (
  python -m minitcad.gui.app %*
)
set "MINITCAD_EXIT=%ERRORLEVEL%"
endlocal & exit /b %MINITCAD_EXIT%
