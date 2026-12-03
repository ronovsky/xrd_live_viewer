@echo off
rem Create a local virtual environment and install dependencies.
cd /d "%~dp0"
where py >nul 2>nul && (py -3 -m venv .venv) || (python -m venv .venv)
if errorlevel 1 (echo Could not create .venv - is Python 3.10+ installed? & pause & exit /b 1)
.venv\Scripts\python -m pip install --upgrade pip
.venv\Scripts\python -m pip install -r requirements.txt
if errorlevel 1 (echo Installation failed. & pause & exit /b 1)
echo.
echo Installed. Start with:  run_viewer.bat "FOLDER"
