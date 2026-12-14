<#
Start-SUNCAT.ps1: open SUNCAT in JupyterLab, ready to use.

    Right-click, Run with PowerShell; or in a terminal: .\Start-SUNCAT.ps1

It uses the project's own Python environment (.venv), checks the pieces JupyterLab needs, and opens JupyterLab in
this folder in your browser. It installs nothing by itself: anything missing is printed with the command to add it.
Close JupyterLab with File, Shut Down (or Ctrl+C in this window).
#>
$ErrorActionPreference = 'Stop'
$Repo = $PSScriptRoot
Set-Location $Repo

$py = Join-Path $Repo '.venv\Scripts\python.exe'
if (-not (Test-Path $py)) {
    Write-Host "No Python environment in $Repo\.venv. Create it as in the README (section 2, Install)." -ForegroundColor Red
    Read-Host 'Press Enter to close'; exit 1
}

$missing = @()
foreach ($m in 'jupyterlab', 'ipywidgets', 'nbstripout', 'suncat') {
    & $py -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('$m') else 1)" 2>$null
    if ($LASTEXITCODE -ne 0) { $missing += $m }
}
if ($missing) {
    Write-Host "Missing in .venv: $($missing -join ', ')" -ForegroundColor Yellow
    Write-Host "Install them once with:" -ForegroundColor Yellow
    Write-Host "    .venv\Scripts\python.exe -m pip install -e "".[lab]""" -ForegroundColor Yellow
    Read-Host 'Press Enter to close'; exit 1
}

# Notebooks are saved with their outputs, which can hold cruise data; nbstripout removes outputs before git sees
# them (.gitattributes names the filter, but each computer must register it once).
$filter = git config --get filter.nbstripout.clean 2>$null
if (-not $filter) {
    Write-Host 'This computer has not registered the nbstripout filter, so notebook outputs could be committed.' -ForegroundColor Yellow
    Write-Host 'Register it once with:   .venv\Scripts\python.exe -m nbstripout --install' -ForegroundColor Yellow
    Write-Host ''
}

$panel = 'processing_scripts\notebook\SUNCAT_control_panel.ipynb'
Write-Host "Opening JupyterLab in $Repo ..." -ForegroundColor Green
if (Test-Path (Join-Path $Repo $panel)) {
    & $py -m jupyter lab --notebook-dir="$Repo" $panel
} else {
    & $py -m jupyter lab --notebook-dir="$Repo"
}
