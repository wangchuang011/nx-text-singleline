@echo off
chcp 65001 >nul
cd /d "%~dp0"
title 文本单线 V3.22 安装程序

echo.
echo  ============================================
echo    文本单线 V3.22 - 自动安装程序
echo    自动查找 UG/NX 安装位置并配置插件
echo  ============================================
echo.

where powershell >nul 2>&1
if errorlevel 1 (
    echo  [错误] 未找到 PowerShell，无法继续。
    pause
    exit /b 1
)

powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1"
if errorlevel 1 (
    echo.
    echo  [安装未完成] 请查看上方红色错误信息。
) else (
    echo.
    echo  [安装完成] 现在可以打开 UG/NX 使用了。
    echo  如果 UG/NX 正在运行，请关闭后重新打开一次。
)
echo.
pause
