@echo off
cd /d "%~dp0Analysis code"
py -3.13 -X utf8 run_analysis.py --steps outputs validate
if errorlevel 1 echo The export stopped. Read the error above.
pause
