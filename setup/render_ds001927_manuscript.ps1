param([string]$DocumentRoot = 'D:\projects\TMS_GWT\manuscript\ds001927_brief_report\20261130')
$ErrorActionPreference = 'Stop'
$taskRoot = $DocumentRoot
$taskPairs = @(
    @('TMS_Workspace_Brief_Report_APA.docx','apa'),
    @('TMS_Workspace_Brief_Report_Frontiers.docx','frontiers'),
    @('TMS_Workspace_Supplement.docx','supplement')
)
$taskWord = New-Object -ComObject Word.Application
$taskWord.Visible = $false
$taskWord.DisplayAlerts = 0
$taskWord.AutomationSecurity = 3
try {
    foreach ($taskPair in $taskPairs) {
        $taskInput = Join-Path $taskRoot $taskPair[0]
        $taskOutput = Join-Path $taskRoot ('qa\' + $taskPair[1])
        [void](New-Item -ItemType Directory -Path $taskOutput -Force)
        $taskDoc = $taskWord.Documents.Open($taskInput, $false, $true, $false)
        try {
            $taskDoc.Repaginate()
            $taskDoc.ExportAsFixedFormat((Join-Path $taskOutput 'document.pdf'), 17)
            Write-Output ('Rendered ' + $taskPair[1] + ' pages=' + $taskDoc.ComputeStatistics(2))
        } finally {
            $taskDoc.Close(0)
            [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskDoc)
        }
    }
} finally {
    $taskWord.Quit(0)
    [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskWord)
}
