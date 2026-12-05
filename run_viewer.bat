@echo off
rem Start the live XRD viewer. Usage: run_viewer.bat [FOLDER] [--poll S] [--depth N] [--phases FILE]
cd /d "%~dp0"
if not exist .venv\Scripts\python.exe (echo Run install.bat first. & pause & exit /b 1)
rem packages added in later versions after a git pull (binary packages only: nothing is compiled)
.venv\Scripts\python.exe -c "import numpy, PySide6, pyqtgraph" 2>nul || (echo Installing missing packages... & .venv\Scripts\python.exe -m pip install -q --prefer-binary -r requirements.txt)
rem h5py reads the sample positions; on Python 3.15 (no h5py package yet) the refinement Python reads them
.venv\Scripts\python.exe -c "import sys; sys.exit(0 if sys.version_info[:2] >= (3, 15) else 1)" 2>nul || (.venv\Scripts\python.exe -c "import h5py" 2>nul || .venv\Scripts\python.exe -m pip install -q --only-binary=:all: h5py)
if exist .venv-refine\Scripts\python.exe (.venv-refine\Scripts\python.exe -c "import h5py" 2>nul || (echo Installing h5py in .venv-refine... & .venv-refine\Scripts\python.exe -m pip install -q --only-binary=:all: h5py))
.venv\Scripts\python.exe -m xrdlive %*
