# Simple resumable downloader: curl -C - loop + size verify + rename
param(
  [Parameter(Mandatory=$true)][string]$Url,
  [Parameter(Mandatory=$true)][string]$Out,
  [int]$MaxTry = 30
)
$ErrorActionPreference = 'Stop'
$probe = curl.exe -s -r 0-0 -D - -o "$Out.probe" $Url
$cr = ($probe | Select-String -Pattern 'content-range').ToString()
$size = [int64]($cr -replace '.*\/','')
Write-Output "total: $size bytes"
Remove-Item "$Out.probe" -ErrorAction SilentlyContinue
for ($i = 1; $i -le $MaxTry; $i++) {
  if ((Test-Path $Out) -and ((Get-Item $Out).Length -eq $size)) { break }
  Write-Output "try $i (have $((Get-Item "$Out.part" -ErrorAction SilentlyContinue).Length))"
  curl.exe -s -C - --ssl-no-revoke -o "$Out.part" $Url
  Start-Sleep 2
}
$final = (Get-Item "$Out.part" -ErrorAction SilentlyContinue).Length
if ($final -eq $size) {
  Move-Item "$Out.part" $Out -Force
  Write-Output "DONE: $Out ($((Get-Item $Out).Length) bytes)"
} else {
  Write-Output "INCOMPLETE: have $final expect $size"
  exit 1
}
