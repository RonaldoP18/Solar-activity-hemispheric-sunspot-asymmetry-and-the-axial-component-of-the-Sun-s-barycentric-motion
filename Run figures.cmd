@echo off
cd /d "%~dp0Analysis code"
py -3.13 -X utf8 run_analysis.py --steps article-figures
if errorlevel 1 echo The figure export stopped. Read the error above.
pause
