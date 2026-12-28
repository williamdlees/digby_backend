# Sleep guard for long-running host processes such as `sandcastle-run`.
#
# Calls Win32 SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED) every 60s,
# which keeps the system awake from idle sleep. The display stays off, and this cannot
# block lid-close hibernation or critical-battery shutdown — those are hard rules.
# Because the call is scoped to this process, the OS releases it as soon as the guard
# exits (it also self-stops when the process it guards has died).

param(
    [int]$IntervalSeconds = 60,
    [string]$WatchCommand
)

Add-Type @"
public class Win32 {
    [DllImport("kernel32.dll", SetLastError = true)]
    public static extern uint SetThreadExecutionState(uint esFlags);

    public const uint ES_CONTINUOUS        = 0x80000000;
    public const uint ES_SYSTEM_REQUIRED   = 0x00000001;
}
"@ | Out-Null

while ($true) {
    [Win32]::SetThreadExecutionState([uint32](0x80000000 -bor 0x00000001)) | Out-Null

    # Exit once the guarded process has gone away, releasing the sleep request.
    if ($WatchCommand) {
        $guard = Get-CimInstance Win32_Process -Filter "Name = 'node.exe'" -ErrorAction SilentlyContinue |
            Where-Object { $_.CommandLine -and $_.CommandLine -like "*$WatchCommand*" }
        if (-not $guard) { break }
    }

    Start-Sleep -Seconds $IntervalSeconds
}