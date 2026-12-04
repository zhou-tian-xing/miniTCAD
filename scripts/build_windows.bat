@echo off
setlocal
cd /d "%~dp0.."
if not "%~1"=="" (
  set "MINITCAD_PYTHON=%~1"
) else if exist ".venv\Scripts\python.exe" (
  set "MINITCAD_PYTHON=.venv\Scripts\python.exe"
) else (
  set "MINITCAD_PYTHON=python"
)
"%MINITCAD_PYTHON%" -c "import PyInstaller, PySide6, matplotlib, numpy, scipy, yaml"
if errorlevel 1 (
  echo Missing build dependencies. Install with: python -m pip install -e ".[gui,build]"
  exit /b 1
)
"%MINITCAD_PYTHON%" -m PyInstaller --noconfirm --clean --onedir --windowed ^
  --name MiniTCAD --paths src ^
  --additional-hooks-dir scripts\pyinstaller_hooks ^
  --add-data "src\minitcad\gui\baseline.yaml;minitcad\gui" ^
  --hidden-import matplotlib.backends.backend_qtagg ^
  --exclude-module PyQt5 --exclude-module PyQt6 ^
  --exclude-module IPython --exclude-module ipykernel --exclude-module notebook ^
  --exclude-module pytest --exclude-module dask --exclude-module pandas ^
  --exclude-module torch --exclude-module tensorflow --exclude-module jax ^
  --exclude-module sympy --exclude-module numba --exclude-module tkinter ^
  apps\minitcad_gui.py
if errorlevel 1 exit /b 1
copy /y LICENSE dist\MiniTCAD\LICENSE.txt >nul
if errorlevel 1 exit /b 1
copy /y docs\GUI_USER_GUIDE.md dist\MiniTCAD\GUI_USER_GUIDE.md >nul
if errorlevel 1 exit /b 1
echo Built dist\MiniTCAD\MiniTCAD.exe. Distribute the entire dist\MiniTCAD directory.
endlocal
