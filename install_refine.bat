@echo off
rem Optional: environment with rietx for Le Bail / Rietveld fits.
rem rietx needs Python 3.11-3.14: its dependency gemmi has no Windows wheels for Python 3.15 yet
rem (pip would try to compile it and fail without a C++ compiler). The viewer itself may use 3.15.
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
  echo No Python 3.11-3.14 found. rietx cannot be installed with Python 3.15 yet.
  echo Install Python 3.14 next to your 3.15 ^(the viewer keeps using 3.15^), then run this file again:
  echo     py install 3.14
  echo or
  echo     winget install -e --id Python.Python.3.14
  echo.
  pause
  exit /b 1
)
echo Using Python %PYV% for .venv-refine

rem an earlier attempt may have created .venv-refine with Python 3.15: remove it
if exist .venv-refine\Scripts\python.exe (
  .venv-refine\Scripts\python -c "import sys; sys.exit(0 if (3, 11) <= sys.version_info[:2] <= (3, 14) else 1)"
  if errorlevel 1 (
    echo Removing .venv-refine made with an unsupported Python
    rmdir /s /q .venv-refine
  )
)
if not exist .venv-refine\Scripts\python.exe (
  py -%PYV% -m venv .venv-refine
  if errorlevel 1 (echo Could not create .venv-refine & pause & exit /b 1)
)

.venv-refine\Scripts\python -m pip install --upgrade pip
.venv-refine\Scripts\python -m pip install --only-binary=gemmi,h5py numpy -r requirements-refine.txt
if errorlevel 1 (echo Installation failed - see above. If only rietx-kernels failed, set RIETX_COMPILED=0 and retry. & pause & exit /b 1)
.venv-refine\Scripts\python -c "import rietx, gemmi; print('rietx', rietx.__version__, 'OK')"
echo.
echo Done. The viewer's Refinement tab finds .venv-refine automatically.
pause
