@echo off
rem Start the live XRD viewer. Usage: run_viewer.bat [FOLDER] [--poll S] [--depth N] [--phases FILE]
cd /d "%~dp0"
if not exist .venv\Scripts\python.exe (echo Run install.bat first. & pause & exit /b 1)
rem packages added in later versions (e.g. h5py for the sample positions) after a git pull
.venv\Scripts\python.exe -c "import numpy, PySide6, pyqtgraph, h5py" 2>nul || (echo Installing missing packages... & .venv\Scripts\python.exe -m pip install -q -r requirements.txt)
.venv\Scripts\python.exe -m xrdlive %*
