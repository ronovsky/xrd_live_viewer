@echo off
rem Optional: environment with rietx for Le Bail / Rietveld (needs Python 3.11 or newer).
cd /d "%~dp0"
where py >/dev/null 2>/dev/null && (py -3 -m venv .venv-refine) || (python -m venv .venv-refine)
if errorlevel 1 (echo Could not create .venv-refine & pause & exit /b 1)
.venv-refine\Scripts\python -m pip install --upgrade pip
.venv-refine\Scripts\python -m pip install -r requirements.txt -r requirements-refine.txt
if errorlevel 1 (echo Installation failed - see above. If only rietx-kernels failed, set RIETX_COMPILED=0 and retry. & pause & exit /b 1)
.venv-refine\Scripts\python -c "import rietx; print(\"rietx\", rietx.__version__, \"OK\")"
echo.
echo Calibrate:  .venv-refine\Scripts\python -m xrdlive.refine calibrate CEO2.xye --plot
