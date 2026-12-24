@echo off
chcp 65001 >nul
cd /d "%~dp0"
title 文本单线 V3.22 卸载程序

echo.
echo  ============================================
echo    文本单线 V3.22 - 卸载程序
echo  ============================================
echo.

powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0uninstall.ps1"
echo.
echo  卸载完成。请重新打开 UG/NX 使配置生效。
echo.
pause
