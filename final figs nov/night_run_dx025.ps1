# Night chain: dx = 0.25 mm, air rho = 12 -> calibrate, then onerun (pre-scaled).
param([string[]]$Modes = @('calibrate', 'onerun'))
# Each stage is a separate MATLAB -batch process with its own log in figures_logs.
$code = 'D:\kwavefolder_dmitriibe\final figs nov\code'
$logs = Join-Path $code 'figures_logs'
$tag  = 'rubfoam_v3air_rho12_dx0.25_'
$status = Join-Path $logs ($tag + 'chain_status.txt')
$matlab = 'C:\Program Files\MATLAB\R2026a\bin\win64\matlab.exe'
$kw = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave'

Set-Location $code
function Write-Status($msg) { "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')  $msg" | Out-File -Append -Encoding utf8 $status }

Write-Status 'chain started'
foreach ($mode in $Modes) {
    $log = Join-Path $logs ($tag + $mode + '_log.txt')
    Write-Status "$mode started (log $log)"
    $cmd = "addpath('$kw'); cd('$code'); DX = 0.25e-3; AIR_RHO = 12; RUN_MODE = '$mode'; case2_elastic_311_rubfoam_v3_air"
    $out = Join-Path $env:TEMP ($tag + $mode + '_stdout.txt')   # MATLAB needs a valid stdout when started hidden
    $p = Start-Process -FilePath $matlab -ArgumentList @('-batch', "`"$cmd`"", '-logfile', "`"$log`"") -PassThru -Wait -WindowStyle Hidden `
         -RedirectStandardOutput $out -RedirectStandardError ($out + '.err') -WorkingDirectory $code
    Write-Status "$mode finished, exit code $($p.ExitCode)"
    if ($p.ExitCode -ne 0) { Write-Status 'chain ABORTED'; exit 1 }
}
Write-Status 'chain DONE'
