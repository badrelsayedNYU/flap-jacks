# Case 1 at rig speed: C1R-1/-2/-3 (flap 0 / +10 / -10) at 3.32 m/s, 352.3 rpm, rig inflow turbulence.
# Optional runs by -Runs: C1R-0 (Case 1 quiet inflow), C1R-4/5/6 (320 rpm). One Fluent session at a time,
# 60 s between launches, finished runs skipped. Stops on a solver failure or negative torque.
# Log: case1\logs\chain_rig.log
param([int]$Iters = 4000, [string]$Runs = "C1R-1,C1R-2,C1R-3", [double]$TuInlet = 0.20, [double]$TvrInlet = 1000)
$ErrorActionPreference = "Continue"
Set-Location C:\FlapJacks_CFD
$py = "C:\FlapJacks_CFD\.venv\Scripts\python.exe"
$log = "C:\FlapJacks_CFD\case1\logs\chain_rig.log"
function Write-Chain($m) { $s = (Get-Date -Format "yyyy-MM-dd HH:mm:ss ") + $m; Add-Content -Encoding utf8 $log $s; Write-Output $s }
function Stop-Chain($m) { Write-Chain "STOP: $m"; exit 2 }
Write-Chain "Case 1 rig chain started (runs $Runs, $Iters it, inlet Tu $TuInlet, ratio $TvrInlet)"
while (Get-Process fl_mpi2610 -ErrorAction SilentlyContinue) { Start-Sleep 30 }

$M = "C:\FlapJacks_CFD\data\case1\mesh"
$RUNDEF = [ordered]@{
    "C1R-1" = @{ mesh = "M2_d0";   rpm = 352.3; tu = $TuInlet; tvr = $TvrInlet }
    "C1R-2" = @{ mesh = "M2_dp10"; rpm = 352.3; tu = $TuInlet; tvr = $TvrInlet }
    "C1R-3" = @{ mesh = "M2_dm10"; rpm = 352.3; tu = $TuInlet; tvr = $TvrInlet }
    "C1R-0" = @{ mesh = "M2_d0";   rpm = 352.3; tu = 0.005;    tvr = 5 }
    "C1R-4" = @{ mesh = "M2_d0";   rpm = 320.0; tu = $TuInlet; tvr = $TvrInlet }
    "C1R-5" = @{ mesh = "M2_dp10"; rpm = 320.0; tu = $TuInlet; tvr = $TvrInlet }
    "C1R-6" = @{ mesh = "M2_dm10"; rpm = 320.0; tu = $TuInlet; tvr = $TvrInlet }
}
foreach ($run in $Runs.Split(",")) {
    $d = $RUNDEF[$run]
    $rj = Get-Content "data\case1\runs\$run\run.json" -Raw -ErrorAction SilentlyContinue | ConvertFrom-Json
    if ($rj -and $rj.hist.Count -gt 0 -and (Test-Path "data\case1\runs\$run\$run.cas.h5")) {
        Write-Chain ("run $run exists ({0} it): skipped" -f $rj.hist[-1].iter)
    } else {
        Write-Chain "solver run $run (mesh $($d.mesh), 3.32 m/s, $($d.rpm) rpm, Tu $($d.tu), ratio $($d.tvr), $Iters it max)"
        & $py scripts\case1_run.py --mesh "$M\$($d.mesh).msh.h5" --run $run --V 3.32 --rpm $d.rpm --iters $Iters --tu-inlet $d.tu --tvr-inlet $d.tvr *>&1 | Out-File -Encoding utf8 "case1\logs\run_${run}_stdout.log"
    }
    $rj = Get-Content "data\case1\runs\$run\run.json" -Raw -ErrorAction SilentlyContinue | ConvertFrom-Json
    if (-not $rj -or $rj.hist.Count -eq 0) { Stop-Chain "solver run $run failed (see case1\logs\case1_run.log)" }
    $last = $rj.hist[-1]
    Write-Chain ("{0}: iter {1}, torque {2:N4} N.m, thrust {3:N3} N, Cp {4:N4}, Ct {5:N4}; Tu by z {6}" -f $run, $last.iter, $last.torque_Nm, $last.thrust_N, $last.Cp, $last.Ct, ($rj.tu_by_z | ConvertTo-Json -Compress))
    & $py scripts\post_case1.py --run $run *>&1 | Out-File -Encoding utf8 "case1\logs\post_${run}.log"
    if ($last.torque_Nm -le 0) { Stop-Chain "$run negative torque" }
    Start-Sleep 60
}
Write-Chain "rig chain done"
