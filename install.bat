@echo off
rem One environment (.venv) for the whole program: viewer, sample positions (h5py) and fits (rietx).
rem It needs Python 3.11-3.14: rietx (gemmi) and h5py have no Windows packages for Python 3.15 yet.
setlocal
cd /d "%~dp0"

set PYV=
for %%v in (3.14 3.13 3.12 3.11) do (
  if not defined PYV (
    py -%%v -c "import sys" >nul 2>nul && set PYV=%%v
  )
)
if not defined PYV (
  echo.
  echo No Python 3.11-3.14 found. Install Python 3.14 ^(next to 3.15 if you have it^), then run this file again:
  echo     py install 3.14
  echo or
  echo     winget install -e --id Python.Python.3.14
  echo.
  pause
  exit /b 1
)
echo Using Python %PYV% for .venv

rem a .venv made with another Python (e.g. 3.15 by earlier versions) is replaced
if exist .venv\Scripts\python.exe (
  .venv\Scripts\python -c "import sys; sys.exit(0 if (3, 11) <= sys.version_info[:2] <= (3, 14) else 1)"
  if errorlevel 1 (
    echo Replacing .venv made with an unsupported Python
    rmdir /s /q .venv
  )
)
if not exist .venv\Scripts\python.exe (
  py -%PYV% -m venv .venv
  if errorlevel 1 (echo Could not create .venv & pause & exit /b 1)
)

.venv\Scripts\python -m pip install --upgrade pip
.venv\Scripts\python -m pip install --only-binary=gemmi,h5py -r requirements.txt
if errorlevel 1 (echo Installation failed - see above. If only rietx-kernels failed, set RIETX_COMPILED=0 and retry. & pause & exit /b 1)
.venv\Scripts\python -c "import PySide6, pyqtgraph, h5py, rietx, gemmi; print('viewer, h5py, rietx', rietx.__version__, 'OK')"
if errorlevel 1 (echo Some packages do not import - see above. & pause & exit /b 1)
echo.
if exist .venv-refine (
  echo The old second environment .venv-refine is no longer needed; you can delete that folder.
)
echo Installed. Start with:  run_viewer.bat "FOLDER"
