# Night extras (run in parallel with night_run_dx025.ps1): 2D comparison runs + 3D timing.
# Each step: separate MATLAB -batch process, log in figures_logs, status in <status file>.
$code = 'D:\kwavefolder_dmitriibe\final figs nov\code'
$logs = Join-Path $code 'figures_logs'
$status = Join-Path $logs 'night_extras_chain_status.txt'
$matlab = 'C:\Program Files\MATLAB\R2026a\bin\win64\matlab.exe'
$kw = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave'
Set-Location $code
function Write-Status($msg) { "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')  $msg" | Out-File -Append -Encoding utf8 $status }

$steps = @(
  @{ name = 'rubfoam_v3air_rho12_onerun_prescaled'; script = 'case2_elastic_311_rubfoam_v3_air'; vars = "AIR_RHO = 12; RUN_MODE = 'onerun';" },
  @{ name = 'rubfoam_v3air_rho12_nolayers_onerun';  script = 'case2_elastic_311_rubfoam_v3_air'; vars = "AIR_RHO = 12; NOLAYERS = true; RUN_MODE = 'onerun';" },
  @{ name = 'rubfoam_v3air_rho12_dx1_calibrate';    script = 'case2_elastic_311_rubfoam_v3_air'; vars = "AIR_RHO = 12; DX = 1e-3; RUN_MODE = 'calibrate';" },
  @{ name = 'rubfoam_v3air_rho12_dx1_onerun';       script = 'case2_elastic_311_rubfoam_v3_air'; vars = "AIR_RHO = 12; DX = 1e-3; RUN_MODE = 'onerun';" },
  @{ name = 'rubfoam3D_rho12_dx1_timing';           script = 'case2_elastic_311_rubfoam_3D';     vars = "DX = 1e-3; T_END = 1.2e-3; RUN_MODE = 'timing';" },
  @{ name = 'rubfoam3D_rho12_dx0.85_timing';        script = 'case2_elastic_311_rubfoam_3D';     vars = "DX = 0.85e-3; T_END = 1.2e-3; RUN_MODE = 'timing';" }
)
Write-Status 'extras chain started'
foreach ($s in $steps) {
    $log = Join-Path $logs ($s.name + '_log.txt')
    $out = Join-Path $env:TEMP ($s.name + '_stdout.txt')
    $cmd = "addpath('$kw'); cd('$code'); $($s.vars) $($s.script)"
    Write-Status "$($s.name) started"
    $p = Start-Process -FilePath $matlab -ArgumentList @('-batch', "`"$cmd`"", '-logfile', "`"$log`"") -PassThru -Wait -WindowStyle Hidden `
         -RedirectStandardOutput $out -RedirectStandardError ($out + '.err') -WorkingDirectory $code
    Write-Status "$($s.name) finished, exit code $($p.ExitCode)"
}
Write-Status 'extras chain DONE'
