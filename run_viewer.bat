@echo off
rem Start the live XRD viewer. Usage: run_viewer.bat [FOLDER] [--poll S] [--depth N] [--phases FILE]
cd /d "%~dp0"
if not exist .venv\Scripts\python.exe (echo Run install.bat first. & pause & exit /b 1)
rem one environment since v0.23 (Python 3.11-3.14 with h5py and rietx); an older .venv still starts
.venv\Scripts\python.exe -c "import sys; sys.exit(0 if (3, 11) <= sys.version_info[:2] <= (3, 14) else 1)" 2>nul || (echo This .venv uses an unsupported Python: run install.bat once ^(one environment for everything^). & goto start)
.venv\Scripts\python.exe -c "import numpy, PySide6, pyqtgraph, h5py, hdf5plugin, rietx" 2>nul || (echo Installing missing packages... & .venv\Scripts\python.exe -m pip install -q --only-binary=gemmi,h5py -r requirements.txt)
:start
.venv\Scripts\python.exe -m xrdlive %*
