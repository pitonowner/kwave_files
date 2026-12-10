# Night 3D run: case2_elastic_311_rubfoam_3D, dx = 1 mm, T_END = 1.2 ms (onerun).
$code = 'D:\kwavefolder_dmitriibe\final figs nov\code'
$logs = Join-Path $code 'figures_logs'
$tag  = 'rubfoam3D_rho12_dx1_'
$status = Join-Path $logs ($tag + 'chain_status.txt')
$matlab = 'C:\Program Files\MATLAB\R2026a\bin\win64\matlab.exe'
$kw = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave'
Set-Location $code
function Write-Status($msg) { "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')  $msg" | Out-File -Append -Encoding utf8 $status }
$log = Join-Path $logs ($tag + 'onerun_log.txt')
$out = Join-Path $env:TEMP ($tag + 'onerun_stdout.txt')
$cmd = "addpath('$kw'); cd('$code'); DX = 1e-3; T_END = 1.2e-3; AIR_RHO = 12; RUN_MODE = 'onerun'; case2_elastic_311_rubfoam_3D"
Write-Status 'onerun started'
$p = Start-Process -FilePath $matlab -ArgumentList @('-batch', "`"$cmd`"", '-logfile', "`"$log`"") -PassThru -Wait -WindowStyle Hidden `
     -RedirectStandardOutput $out -RedirectStandardError ($out + '.err') -WorkingDirectory $code
Write-Status "onerun finished, exit code $($p.ExitCode)"
