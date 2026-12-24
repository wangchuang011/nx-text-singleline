$ErrorActionPreference = "Continue"
$AppRoot   = Join-Path $env:LOCALAPPDATA "TextSingleLine"
$InstallDir= Join-Path $AppRoot "V3.22"
$CfgFile   = Join-Path $AppRoot "custom_dirs_nx.dat"
$StateFile = Join-Path $InstallDir "install_state.json"
$EnvName   = "UGII_CUSTOM_DIRECTORY_FILE"

function Log($m) { Write-Host "[TextSingleLine uninstall] $m" }

# restore original environment variable
if (Test-Path $StateFile) {
    try {
        $s = Get-Content $StateFile -Raw | ConvertFrom-Json
        if ($s.origUser) {
            [Environment]::SetEnvironmentVariable($EnvName, [string]$s.origUser, "User")
            Log "Restored user env $EnvName = $($s.origUser)"
        } else {
            [Environment]::SetEnvironmentVariable($EnvName, $null, "User")
            Log "Removed user env $EnvName (was not set before install)"
        }
    } catch {
        Log "WARN: could not read state file: $_"
    }
} else {
    [Environment]::SetEnvironmentVariable($EnvName, $null, "User")
    Log "Removed user env $EnvName (no state file found)"
}

if (Test-Path $CfgFile) { Remove-Item $CfgFile -Force; Log "Removed $CfgFile" }
if (Test-Path $InstallDir) { Remove-Item $InstallDir -Recurse -Force; Log "Removed $InstallDir" }

try {
    $desktop = [Environment]::GetFolderPath("Desktop")
    $lnk = Join-Path $desktop "TextSingleLine NX.lnk"
    if (Test-Path $lnk) { Remove-Item $lnk -Force; Log "Removed desktop shortcut" }
} catch {}

Log "=== UNINSTALL DONE. Restart NX. ==="
