@echo off
setlocal
powershell.exe -NoLogo -NoProfile -NonInteractive -Command "$distro=$env:YUANHE_WSL_DISTRO; if ([string]::IsNullOrWhiteSpace($distro)) { $distro='Ubuntu-22.04' }; wsl.exe -d $distro -- systemctl --user start yuanhe-sudo-workbench.service; exit $LASTEXITCODE"
if not "%errorlevel%"=="0" goto failed
curl.exe --noproxy 127.0.0.1 --fail --silent --show-error --retry 12 --retry-connrefused --retry-delay 1 --max-time 5 --output NUL http://127.0.0.1:8877/api/v1/versions
if not "%errorlevel%"=="0" goto failed
start "" "http://127.0.0.1:8877/"
exit /b 0
:failed
echo SUDO could not start. Check the WSL distribution and yuanhe-sudo-workbench.service installation.
pause
exit /b 1
