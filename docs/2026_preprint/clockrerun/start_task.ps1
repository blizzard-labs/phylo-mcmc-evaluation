# Register and start a Windows scheduled task that runs the rerun inside WSL.
# The task keeps running when Remote Desktop disconnects (the user session stays signed in), and starts
# again at the next sign-in after a reboot; run.py then resumes, redoing only unfinished chains.
# Usage (PowerShell):  .\start_task.ps1 -Distro Ubuntu -RepoInWsl /home/<user>/phylo-mcmc-evaluation
param([string]$Distro = "Ubuntu", [Parameter(Mandatory)][string]$RepoInWsl, [int]$Parallel = 12,
      [string]$StatusDir = "$env:USERPROFILE\src\clockrerun-status")
New-Item -ItemType Directory -Force $StatusDir | Out-Null
$statusWsl = (wsl.exe -d $Distro -- wslpath -a ($StatusDir -replace '\\','\\')).Trim()
$cmd = "cd $RepoInWsl && PARALLEL=$Parallel STATUS_DIR='$statusWsl' bash docs/2026_preprint/clockrerun/run_all.sh >> `$HOME/clockrerun/run_all.log 2>&1"
$action = New-ScheduledTaskAction -Execute "wsl.exe" -Argument "-d $Distro -- bash -lc `"$cmd`""
$trigger = New-ScheduledTaskTrigger -AtLogOn -User $env:USERNAME
$settings = New-ScheduledTaskSettingsSet -ExecutionTimeLimit ([TimeSpan]::Zero) -AllowStartIfOnBatteries `
  -DontStopIfGoingOnBatteries -MultipleInstances IgnoreNew -StartWhenAvailable
Register-ScheduledTask -TaskName "ClockRerun" -Action $action -Trigger $trigger -Settings $settings -Force | Out-Null
powercfg /change standby-timeout-ac 0      # no sleep on AC power while the runs go
Start-ScheduledTask -TaskName "ClockRerun"
Write-Host "Started. Progress: $StatusDir\progress.json and runner.log"
