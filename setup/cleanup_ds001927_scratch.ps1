param([Parameter(Mandatory=$true)][string]$Batch)
$ErrorActionPreference = 'Stop'
if ($Batch -notmatch '^[a-z0-9_]+$') { throw 'Invalid batch' }
$storageRoot = [IO.Path]::GetFullPath('E:\data\TMS_GWT\ds001927_20261126\downstream')
$batchRoot = [IO.Path]::GetFullPath((Join-Path $storageRoot $Batch))
if ([IO.Path]::GetDirectoryName($batchRoot) -ne $storageRoot) { throw 'Batch escaped storage root' }
$logRoot = Join-Path $PSScriptRoot '..\logs\ds001927_downstream_20261127'
$receiptFile = Join-Path (Join-Path $logRoot $Batch) 'cleanup_authorization.json'
$receipt = Get-Content -LiteralPath $receiptFile -Raw | ConvertFrom-Json
if ($receipt.batch -ne $batchRoot -or $receipt.validated_promoted_outputs -ne $true) { throw 'Missing validation' }
$allowed = @('data\conn_input\ds001927', 'results\timeseries_intermediate\ds001927', 'tmp')
foreach ($relative in $allowed) {
    $target = [IO.Path]::GetFullPath((Join-Path $batchRoot $relative))
    if (-not $target.StartsWith($batchRoot + '\', [StringComparison]::OrdinalIgnoreCase)) { throw 'Target escaped batch' }
    if (-not (Test-Path -LiteralPath $target)) { continue }
    $item = Get-Item -LiteralPath $target -Force
    if ($item.Attributes -band [IO.FileAttributes]::ReparsePoint) { throw 'Refusing linked target' }
    $links = Get-ChildItem -LiteralPath $target -Force -Recurse | Where-Object { $_.Attributes -band [IO.FileAttributes]::ReparsePoint }
    if ($links) { throw 'Refusing tree containing links' }
    Write-Output ('Removing validated scratch: ' + $target)
    Remove-Item -LiteralPath $target -Recurse -Force
}
