# Registers the two scheduled tasks for the mpfn search campaign (see README.md).
# Safe to re-run: it replaces the tasks.  Run from any PowerShell:
#   powershell -ExecutionPolicy Bypass -File tools\campaign\install_tasks.ps1
param([string]$Python = "")
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
if (-not $Python) { $Python = (Get-Command python.exe).Source }
$pyw = Join-Path (Split-Path $Python) "pythonw.exe"      # windowless interpreter: no console pop-ups
if (Test-Path $pyw) { $Python = $pyw }
$user = "$env:USERDOMAIN\$env:USERNAME"

# Conductor: every 10 minutes, at logon, and (elevated only) at boot with S4U = runs with nobody logged on.
$act = New-ScheduledTaskAction -Execute $Python -Argument "`"$here\conductor.py`"" -WorkingDirectory $here
$admin = ([Security.Principal.WindowsPrincipal][Security.Principal.WindowsIdentity]::GetCurrent()).IsInRole([Security.Principal.WindowsBuiltInRole]::Administrator)
$trg = @((New-ScheduledTaskTrigger -AtLogOn -User $user),
         (New-ScheduledTaskTrigger -Once -At (Get-Date).AddMinutes(1) -RepetitionInterval (New-TimeSpan -Minutes 10)))
if ($admin) { $trg = @((New-ScheduledTaskTrigger -AtStartup)) + $trg }   # boot trigger needs admin
$set = New-ScheduledTaskSettingsSet -StartWhenAvailable -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries `
        -MultipleInstances IgnoreNew -ExecutionTimeLimit (New-TimeSpan -Hours 1)
if ($admin) { $prin = New-ScheduledTaskPrincipal -UserId $user -LogonType S4U -RunLevel Limited }
else { $prin = New-ScheduledTaskPrincipal -UserId $user -LogonType Interactive -RunLevel Limited
       Write-Host "Not elevated: the conductor will run only while you are logged on (run elevated to also run at boot)." }
Register-ScheduledTask -TaskName "MpfnCampaignConductor" -Action $act -Trigger $trg -Settings $set -Principal $prin -Force | Out-Null

# Weekly merge: Sundays 23:30, needs the logged-on session for git credentials.
$act2 = New-ScheduledTaskAction -Execute $Python -Argument "`"$here\weekly_merge.py`"" -WorkingDirectory $here
$trg2 = New-ScheduledTaskTrigger -Weekly -DaysOfWeek Sunday -At 23:30
$set2 = New-ScheduledTaskSettingsSet -StartWhenAvailable -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries `
        -MultipleInstances IgnoreNew -ExecutionTimeLimit (New-TimeSpan -Hours 6)
$prin2 = New-ScheduledTaskPrincipal -UserId $user -LogonType Interactive -RunLevel Limited
Register-ScheduledTask -TaskName "MpfnCampaignWeeklyMerge" -Action $act2 -Trigger $trg2 -Settings $set2 -Principal $prin2 -Force | Out-Null
Get-ScheduledTask -TaskName "MpfnCampaign*" | Select-Object TaskName, State | Format-Table -AutoSize
