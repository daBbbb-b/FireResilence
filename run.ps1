param(
    [ValidateSet('all','data','network','simulate','visualize','validate')]
    [string]$Stage = 'all',
    [int]$Limit = 0,
    [string]$Geoid = '',
    [string]$UnitId = '',
    [string]$Python = 'E:\anaconda3\envs\society\python.exe'
)
$env:PYTHONIOENCODING = 'utf-8'
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:PYTHONPYCACHEPREFIX = Join-Path $PSScriptRoot 'temp\python'
$taskArgs = @('-B', '-m', 'src.run', $Stage)
if ($Limit -gt 0) { $taskArgs += @('--limit', "$Limit") }
if ($UnitId) { $taskArgs += @('--unit-id', $UnitId) }
elseif ($Geoid) { $taskArgs += @('--unit-id', $Geoid) }
Push-Location -LiteralPath $PSScriptRoot
try {
    & $Python @taskArgs
    exit $LASTEXITCODE
} finally {
    Pop-Location
}
