param([string]$NxPath = "")
$ErrorActionPreference = "Stop"

$Root      = Split-Path -Parent $MyInvocation.MyCommand.Path
$Payload   = Join-Path $Root "payload"
$AppRoot   = Join-Path $env:LOCALAPPDATA "TextSingleLine"
$InstallDir= Join-Path $AppRoot "V3.22"
$CfgFile   = Join-Path $AppRoot "custom_dirs_nx.dat"
$StateFile = Join-Path $InstallDir "install_state.json"
$EnvName   = "UGII_CUSTOM_DIRECTORY_FILE"

function Log($m) { Write-Host "[TextSingleLine] $m" }
function Norm([string]$p) { if ($p) { return $p.TrimEnd([char]92) } return "" }

function Get-NxBaseDirs {
    # 按优先级收集候选目录：环境变量 -> 注册表卸载项 -> 注册表NX键 -> 各盘常见路径
    $cands = @()
    # 1. 当前运行/用户/系统环境变量（最可能是用户正在用的版本）
    foreach ($scope in @("Process", "User", "Machine")) {
        try {
            $v = [Environment]::GetEnvironmentVariable("UGII_BASE_DIR", $scope)
            if ($v) { $cands += (Norm $v) }
        } catch {}
    }
    # 2. 注册表卸载项
    $regKeys = @(
        "HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\*",
        "HKLM:\SOFTWARE\WOW6432Node\Microsoft\Windows\CurrentVersion\Uninstall\*",
        "HKCU:\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\*"
    )
    foreach ($k in $regKeys) {
        try {
            Get-ItemProperty $k -ErrorAction SilentlyContinue | Where-Object {
                ([string]$_.DisplayName) -match "NX|Designcenter|Siemens|UG"
            } | ForEach-Object {
                $v = [string]$_.InstallLocation
                if ($v) { $cands += (Norm $v) }
            }
        } catch {}
    }
    # 3. 注册表 Siemens NX 键
    foreach ($k in @("HKLM:\SOFTWARE\Siemens\NX", "HKLM:\SOFTWARE\WOW6432Node\Siemens\NX", "HKCU:\SOFTWARE\Siemens\NX")) {
        try {
            if (Test-Path $k) {
                Get-ItemProperty $k -ErrorAction SilentlyContinue | ForEach-Object {
                    foreach ($p in @("InstallPath", "BaseDir", "InstallDir")) {
                        $v = [string]$_.$p
                        if ($v) { $cands += (Norm $v) }
                    }
                }
                Get-ChildItem $k -ErrorAction SilentlyContinue | ForEach-Object {
                    $v = [string](Get-ItemProperty $_.PSPath -ErrorAction SilentlyContinue).InstallPath
                    if ($v) { $cands += (Norm $v) }
                }
            }
        } catch {}
    }
    # 4. 各盘常见安装路径
    foreach ($d in @(Get-PSDrive -PSProvider FileSystem | ForEach-Object { $_.Root })) {
        foreach ($sub in @("Program Files\Siemens", "Program Files (x86)\Siemens", "Program Files\UGS", "Siemens", "UGS")) {
            $base = Join-Path $d $sub
            if (Test-Path $base) {
                Get-ChildItem $base -Directory -ErrorAction SilentlyContinue | ForEach-Object { $cands += (Norm $_.FullName) }
            }
        }
    }
    # 去重并过滤有效目录，保持优先级顺序
    $out = @()
    $seen = @{}
    foreach ($c in $cands) {
        if ($c -and (Test-Path $c) -and (-not $seen.ContainsKey($c))) {
            $seen[$c] = 1
            $out += $c
        }
    }
    return @($out)
}

function Find-Ugraf([string]$base) {
    foreach ($rel in @("NXBIN\ugraf.exe", "UGII\ugraf.exe")) {
        $p = Join-Path $base $rel
        if (Test-Path $p) { return $p }
    }
    return ""
}

Log "=== TextSingleLine installer V3.22 ==="

if (-not (Test-Path (Join-Path $Payload "application\wt_singleline.py"))) {
    throw "Payload missing: application\wt_singleline.py (install package incomplete)"
}

# 1) 定位 NX
$nxBase = ""
$ugraf  = ""
if ($NxPath -and (Test-Path $NxPath)) {
    $nxBase = Norm $NxPath
    $ugraf  = Find-Ugraf $nxBase
}
if (-not $ugraf) {
    foreach ($c in (Get-NxBaseDirs)) {
        $u = Find-Ugraf $c
        if ($u) { $nxBase = $c; $ugraf = $u; break }
    }
}
if (-not $ugraf) {
    Log "Could not locate NX automatically."
    $answer = Read-Host "Enter the NX install folder (the one containing NXBIN or UGII), or press ENTER to skip desktop shortcut"
    if ($answer -and (Test-Path $answer)) {
        $nxBase = Norm $answer
        $ugraf  = Find-Ugraf $nxBase
    }
}
if ($ugraf) {
    Log "NX folder : $nxBase"
    Log "NX exe    : $ugraf"
} else {
    Log "NX exe    : (not found - plugin will still install; create a shortcut manually if needed)"
}

# 2) 记录原始环境变量，便于卸载恢复
$origUser    = [Environment]::GetEnvironmentVariable($EnvName, "User")
$origMachine = [Environment]::GetEnvironmentVariable($EnvName, "Machine")
$origCfg = ""
if ($origUser -and (Test-Path $origUser)) { $origCfg = $origUser }
elseif ($origMachine -and (Test-Path $origMachine)) { $origCfg = $origMachine }
$origLines = @()
if ($origCfg) {
    $origLines = @(Get-Content $origCfg | ForEach-Object { $_.Trim() } | Where-Object { $_ -and (-not $_.StartsWith("#")) })
}

# 3) 用 robocopy 复制到本地稳定目录（支持深层长路径 / node_modules）
if (Test-Path $InstallDir) { Remove-Item $InstallDir -Recurse -Force }
New-Item -ItemType Directory -Path $InstallDir -Force | Out-Null
[void](robocopy $Payload $InstallDir /E /NFL /NDL /NJH /NJS /NP /R:1 /W:1)
if ($LASTEXITCODE -ge 8) { throw "robocopy failed with code $LASTEXITCODE" }
Log "Installed files to: $InstallDir"

# 4) 写 custom-dir 文件（合并，不丢弃原有插件目录）
$lines = New-Object System.Collections.Generic.List[string]
foreach ($l in $origLines) { if ($l -ne $InstallDir) { $lines.Add($l) } }
$lines.Add($InstallDir)
$utf8NoBom = New-Object System.Text.UTF8Encoding($false)
[System.IO.File]::WriteAllLines($CfgFile, [string[]]$lines.ToArray(), $utf8NoBom)
[Environment]::SetEnvironmentVariable($EnvName, $CfgFile, "User")
Log "Custom dir file : $CfgFile"
Log "User env $EnvName -> $CfgFile"

# 5) 保存状态供卸载使用
$state = [ordered]@{
    version     = "V3.22"
    installedAt = (Get-Date).ToString("s")
    installDir  = $InstallDir
    cfgFile     = $CfgFile
    nxBase      = $nxBase
    ugraf       = $ugraf
    envName     = $EnvName
    origUser    = $origUser
    origMachine = $origMachine
    origCfg     = $origCfg
    origLines   = $origLines
}
$json = $state | ConvertTo-Json -Depth 6
[System.IO.File]::WriteAllText($StateFile, $json, $utf8NoBom)

# 6) 验证内置 Node 运行时
$node = Join-Path $InstallDir "engine\bin\node.exe"
if (Test-Path $node) {
    $nv = & $node --version 2>&1
    Log "Bundled Node    : $nv"
} else {
    Log "WARN: bundled node.exe missing"
}

# 7) 桌面快捷方式
if ($ugraf) {
    try {
        $desktop = [Environment]::GetFolderPath("Desktop")
        $lnk = Join-Path $desktop "TextSingleLine NX.lnk"
        $ws = New-Object -ComObject WScript.Shell
        $sc = $ws.CreateShortcut($lnk)
        $sc.TargetPath = $ugraf
        $sc.WorkingDirectory = (Split-Path $ugraf)
        $sc.Description = "Open NX with TextSingleLine plugin loaded"
        $sc.Save()
        Log "Desktop shortcut: $lnk"
    } catch {
        Log "WARN: could not create desktop shortcut: $_"
    }
}

Log "=== INSTALL DONE ==="
Log "Open NX from the desktop shortcut or Start menu."
Log "New menu appears (see README for the Chinese names)."
Log "If NX was already running, close and reopen it once."
