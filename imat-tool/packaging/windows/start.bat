@echo off
rem Start the Human-GEM iMAT browser GUI on Windows (UNTESTED).
rem Double-click this file. First launch creates a private .venv (Python 3.10 + internet once).
rem For the terminal version run:  start.bat --cli
cd /d "%~dp0"
set ENTRY=imat_gui.py
if /i "%~1"=="--cli" (
    set ENTRY=patient_specific_imat_run.py
    shift
)
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" "%ENTRY%" %1 %2 %3 %4 %5 %6 %7 %8 %9
    goto done
)
where py >nul 2>nul
if %errorlevel%==0 (
    py -3.10 -c "import sys" >nul 2>nul
    if not errorlevel 1 (
        py -3.10 "%ENTRY%" %1 %2 %3 %4 %5 %6 %7 %8 %9
        goto done
    )
)
python -c "import sys; sys.exit(sys.version_info[:2] != (3, 10))" >nul 2>nul
if not errorlevel 1 (
    python "%ENTRY%" %1 %2 %3 %4 %5 %6 %7 %8 %9
    goto done
)
echo ERROR: Python 3.10 was not found.
echo Install Python 3.10 from https://www.python.org/downloads/ (tick "Add python.exe to PATH"),
echo or with uv:  uv python install 3.10
echo then double-click start.bat again.
:done
if errorlevel 1 pause
