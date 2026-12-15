@echo off
rem double-click or run from cmd: build.bat [preset]; the work is done by build.ps1
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0build.ps1" %*
set rc=%errorlevel%
rem keep the window open only on a double-click: only Explorer's cmd /c ""path" " ends in " "
echo(%cmdcmdline%| find /i "%~nx0"" """ >nul && pause
exit /b %rc%
