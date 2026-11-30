param([string]$AdoptBatch = 'cohort_s004_s005_20261128', [int]$AdoptPid = 78252)
$ErrorActionPreference = 'Stop'
$projectRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$python = 'C:\Miniforge3\envs\gwt\python.exe'
$runner = Join-Path $PSScriptRoot 'run_ds001927_cohort_supervisor.py'
$guardLog = Join-Path $projectRoot 'logs\ds001927_downstream_20261127\full_cohort_guard.log'
for ($attempt = 1; $attempt -le 3; $attempt++) {
    ('{0:o} Starting supervisor attempt {1}' -f (Get-Date), $attempt) | Out-File -LiteralPath $guardLog -Append -Encoding utf8
    $stamp = [DateTime]::UtcNow.ToString('yyyyMMddTHHmmssfff')
    $stdoutFile = Join-Path $projectRoot ('logs\ds001927_downstream_20261127\supervisor_' + $stamp + '_stdout.log')
    $stderrFile = Join-Path $projectRoot ('logs\ds001927_downstream_20261127\supervisor_' + $stamp + '_stderr.log')
    $process = Start-Process -FilePath $python -ArgumentList @('-X','utf8','-u',$runner,'--adopt-batch',$AdoptBatch,'--adopt-pid',[string]$AdoptPid,'--execute') -WorkingDirectory $projectRoot -WindowStyle Hidden -RedirectStandardOutput $stdoutFile -RedirectStandardError $stderrFile -PassThru
    $process.WaitForExit()
    $code = $process.ExitCode
    if ($code -eq 0) { exit 0 }
    ('{0:o} Supervisor exit {1}; restarting after 30 seconds' -f (Get-Date), $code) | Out-File -LiteralPath $guardLog -Append -Encoding utf8
    Start-Sleep -Seconds 30
}
throw 'Supervisor failed three times; see full_cohort_guard.log'
