@echo off
cd /d "%~dp0Analysis code"
py -3.13 -X utf8 run_analysis.py --steps all
if errorlevel 1 echo The analysis stopped. Read the error above.
pause
