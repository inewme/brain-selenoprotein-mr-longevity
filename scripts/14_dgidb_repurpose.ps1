# dgidb_batch.ps1 - DGIdb drug repurposing for grade A+B genes (GraphQL)
$base = 'D:\code\bioinformatics\life\sl'
$genes = (Import-Csv "$base\results\evidence_grade.csv" | Where-Object { $_.grade -in 'A','B' }).gene_symbol
Write-Output "genes: $($genes.Count)"

$chunks = for ($i = 0; $i -lt $genes.Count; $i += 20) { , ($genes[$i..([Math]::Min($i+19, $genes.Count-1))]) }

$rows = foreach ($ch in $chunks) {
  $geneList = ($ch | ForEach-Object { '\"' + $_ + '\"' }) -join ','
  $body = '{"query":"query { genes(names: [' + $geneList + ']) { nodes { name interactions { drug { name conceptId approved } interactionScore interactionTypes { type } } } } }"}'
  Set-Content -Path "$base\scripts\_dgidb_body.json" -Value $body -Encoding ASCII
  $r = & curl.exe --ssl-no-revoke -s -X POST -H "Content-Type: application/json" -d "@$base\scripts\_dgidb_body.json" https://dgidb.org/api/graphql
  if (-not $r) { Write-Output "EMPTY chunk ($($ch.Count) genes)"; continue }
  if ($r -match '"errors"') { Write-Output "ERR chunk: $($r.Substring(0,[Math]::Min(200,$r.Length)))"; continue }
  $j = $r | ConvertFrom-Json
  foreach ($n in $j.data.genes.nodes) {
    if ($null -eq $n.interactions) { continue }
    foreach ($it in $n.interactions) {
      foreach ($t in @($it.interactionTypes)) {
        [pscustomobject]@{
          gene      = $n.name
          drug      = $it.drug.name
          conceptId = $it.drug.conceptId
          approved  = $it.drug.approved
          score     = [math]::Round($it.interactionScore, 2)
          itype     = $t.type
        }
      }
    }
  }
  Start-Sleep 2
}

$rows = @($rows | Where-Object { $_ })
Write-Output "total rows: $($rows.Count)"
if ($rows.Count -gt 0) {
  $rows | Sort-Object gene, score -Descending | Export-Csv -Path "$base\results\drug_repurpose.csv" -NoTypeInformation -Encoding UTF8
  $rows | Group-Object gene | ForEach-Object {
    $top = $_.Group | Sort-Object score -Descending | Select-Object -First 1
    "$($_.Name): $($_.Count) drugs, top=$($top.drug) (score=$($top.score))"
  } | Select-Object -First 25
}
