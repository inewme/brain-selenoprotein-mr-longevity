# Parallel ranged downloader: N concurrent segments + auto-retry + final merge
param(
  [Parameter(Mandatory=$true)][string]$Url,
  [Parameter(Mandatory=$true)][string]$OutPath,
  [int]$Seg = 16
)
$ErrorActionPreference = 'Stop'
$Out = $OutPath

# 1. total size
$hdr = curl.exe -k -sI $Url | Select-String -Pattern 'content-length'
$size = [int64]($hdr.ToString().Split()[-1])
Write-Output "total: $size bytes, segments: $Seg"

$chunk = [math]::Ceiling($size / $Seg)
$parts = @()

# 2. build segment table
for ($i = 0; $i -lt $Seg; $i++) {
  $s = [int64]$i * $chunk
  $e = [math]::Min($s + $chunk - 1, $size - 1)
  if ($s -gt $e) { break }
  $len = $e - $s + 1
  $tag = '{0:d3}' -f $i
  $p = "${Out}.part$tag"
  $parts += [pscustomobject]@{ idx = $i; path = $p; start = $s; end = $e; len = $len }
}

$running = @{}
function Start-Part($pt) {
  if ((Test-Path $pt.path) -and ((Get-Item $pt.path).Length -eq $pt.len)) { return }
  Remove-Item $pt.path -ErrorAction SilentlyContinue
  $tmpFile = "$($pt.path).tmp"
  $range = "$($pt.start)-$($pt.end)"
  Write-Output "seg $($pt.idx): range $range"
  $proc = Start-Process -FilePath curl.exe -ArgumentList @('-k','--ssl-no-revoke','-s','--speed-limit','20480','--speed-time','30','-r',$range,'-o',$tmpFile,$Url) -PassThru -WindowStyle Hidden
  $running[$pt.idx] = @{ proc = $proc; seg = $pt; s0 = $pt.start }
}

# initial launch
foreach ($pt in $parts) { Start-Part $pt }

# poll: rename done parts, restart failed ones (resuming from tmp length)
while ($running.Count -gt 0) {
  Start-Sleep 5
  $done = @()
  foreach ($k in @($running.Keys)) {
    $e = $running[$k]
    $tmp = "$($e.seg.path).tmp"
    if ($e.proc.HasExited) {
      $have = 0
      if (Test-Path $tmp) { $have = (Get-Item $tmp).Length }
      $expect = $e.seg.end - $e.s0 + 1
      if ($have -eq $expect) {
        Move-Item $tmp $e.seg.path -Force
        Write-Output "seg $($e.seg.idx) OK"
        $done += $k
      } else {
        $s2 = $e.s0 + $have
        if ($s2 -le $e.seg.end) {
          $range = "$s2-$($e.seg.end)"
          $proc = Start-Process -FilePath curl.exe -ArgumentList @('-k','--ssl-no-revoke','-s','--speed-limit','20480','--speed-time','30','-r',$range,'-o',$tmp,$Url) -PassThru -WindowStyle Hidden
          $running[$k].proc = $proc
          $running[$k].s0 = $s2
        }
      }
    }
  }
  foreach ($k in $done) { $running.Remove($k) }
}

# 3. verify and merge
$ok = $true
foreach ($pt in $parts) {
  if (-not (Test-Path $pt.path) -or ((Get-Item $pt.path).Length -ne $pt.len)) { $ok = $false; Write-Output "seg $($pt.idx) BAD" }
}
if (-not $ok) { throw "segment verification failed" }

$fsOut = [IO.File]::Create($Out)
foreach ($pt in $parts) {
  $fsIn = [IO.File]::OpenRead($pt.path)
  $fsIn.CopyTo($fsOut)
  $fsIn.Close()
  Remove-Item $pt.path
}
$fsOut.Close()
$final = (Get-Item $Out).Length
Write-Output "MERGED: $final bytes (expect $size)"
if ($final -ne $size) { throw "merged size mismatch" }
Write-Output "DONE"
