# benchmark.ps1
# Windows equivalent of "gtime -v" for timing the FASTA compressor/decompressor.
# No extra tools needed, this uses PowerShell's built-in process tracking.
#
# Usage:
#   .\benchmark.ps1 -ExePath .\Compression_Genome_MT.exe -Args "-i small.fasta -t 2" -OutFile small.cmp

param(
    [Parameter(Mandatory=$true)][string]$ExePath,
    [Parameter(Mandatory=$true)][string]$Args,
    [Parameter(Mandatory=$true)][string]$OutFile
)

$resolvedExe = (Resolve-Path $ExePath -ErrorAction Stop).Path

$sw = [System.Diagnostics.Stopwatch]::StartNew()

$psi = New-Object System.Diagnostics.ProcessStartInfo
$psi.FileName = $resolvedExe
$psi.Arguments = $Args
$psi.UseShellExecute = $false
$psi.RedirectStandardOutput = $true
$psi.WorkingDirectory = (Get-Location).Path

$proc = [System.Diagnostics.Process]::Start($psi)

# Read stdout on a background job so this thread is free to poll memory
# at the same time (reading stdout and polling at once, instead of one
# after the other, is what actually lets us catch the real peak).
$fileStream = [System.IO.File]::Create($OutFile)
$copyTask = $proc.StandardOutput.BaseStream.CopyToAsync($fileStream)

$peakMB = 0
while (-not $proc.HasExited) {
    try {
        $proc.Refresh()
        $currentMB = [math]::Round($proc.WorkingSet64 / 1MB, 2)
        if ($currentMB -gt $peakMB) { $peakMB = $currentMB }
    } catch { }
    Start-Sleep -Milliseconds 50
}
$copyTask.Wait()
$fileStream.Close()
$proc.WaitForExit()

$sw.Stop()

$elapsed = $sw.Elapsed
$cpuTime = $proc.TotalProcessorTime
$cores = [Environment]::ProcessorCount
$cpuPercent = if ($elapsed.TotalSeconds -gt 0) { [math]::Round(($cpuTime.TotalSeconds / $elapsed.TotalSeconds) * 100, 1) } else { 0 }

$results = @(
    "Command:              $ExePath $Args"
    "Exit code:            $($proc.ExitCode)"
    "Elapsed (wall clock): $elapsed"
    "Total CPU time:       $cpuTime"
    "CPU cores available:  $cores"
    "Percent of CPU used:  $cpuPercent%"
    "Peak working set:     $peakMB MB (sampled every 50ms while running)"
)

$logFile = "$OutFile.stats.txt"
$results | Out-File -FilePath $logFile -Encoding utf8
$results | ForEach-Object { Write-Host $_ }

Write-Host ""
Write-Host "(also saved to $logFile)"