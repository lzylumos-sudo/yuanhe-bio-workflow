@echo off
setlocal
if not defined YUANHE_WSL_DISTRO set "YUANHE_WSL_DISTRO=Ubuntu-22.04"
wsl.exe -d "%YUANHE_WSL_DISTRO%" -- systemctl --user start yuanhe-sudo-workbench.service
if errorlevel 1 goto failed
wsl.exe -d "%YUANHE_WSL_DISTRO%" -- curl --noproxy localhost --fail --silent --show-error --retry 8 --retry-connrefused --retry-delay 1 --max-time 5 --output /dev/null http://localhost:8877/api/v1/versions
if errorlevel 1 goto failed
start "" "http://127.0.0.1:8877/"
exit /b 0
:failed
echo SUDO could not start. Check the WSL distribution and yuanhe-sudo-workbench.service installation.
pause
exit /b 1
