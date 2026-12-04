<#
Run: powershell -NoProfile -File .\extract_dpyd.ps1
Replay: powershell -NoProfile -File .\extract_dpyd.ps1 -CachedGene path\to\gene.json
The CSV is the first 25 rows in server order. A capped gene result is incomplete.
#>
param([string]$CachedGene, [switch]$CheckControls, [string]$OutDir = (Join-Path (Split-Path $PSScriptRoot) 'local/gidb'))
$ErrorActionPreference = 'Stop'
$endpoint = 'https://ibdc.dbt.gov.in/gidb/api/query.php'
function Invoke-Gidb($payload) {
    Invoke-RestMethod -Method Post -Uri $endpoint -ContentType 'application/json' `
        -Body (ConvertTo-Json -InputObject $payload -Compress) -TimeoutSec 45
}
if ($CachedGene) {
    $response = Get-Content -Raw -LiteralPath $CachedGene | ConvertFrom-Json
} else {
    $response = Invoke-Gidb @{type='gene'; genes='DPYD'}
}
$rows = @($response.results.DPYD.variants)
if (!$response.results.DPYD -or !$rows[0] -or $rows.Count -ne $response.results.DPYD.count) {
    throw 'Missing or inconsistent DPYD result.'
}
$controls = [ordered]@{rs3918290='chr1_97450058_C_T'; rs75017182='chr1_97579893_G_C'}
$dent = 0
$gtAbove = 0
$acMismatch = 0
$mafMismatch = 0
$altMismatch = 0
$idMismatch = 0
foreach ($row in $rows) {
    if ($row.AN -ne 2 * ($row.HOM_A1 + $row.HOM_A2 + $row.HET)) { $dent++ }
    if ($row.NS_GT -gt $row.NS) { $gtAbove++ }
    if ($row.AC -ne 2 * $row.HOM_A1 + $row.HET) { $acMismatch++ }
    if ($row.GIDB_ID -ne "$($row.CHROM)_$($row.POS)_$($row.REF)_$($row.ALT)") { $idMismatch++ }
    if ($row.AN -gt 0) {
        $fraction = $row.AC / $row.AN
        if ([Math]::Abs($fraction - $row.freq) -gt 0.000001) { $altMismatch++ }
        if ([Math]::Abs([Math]::Min($fraction,1-$fraction) - $row.freq) -gt 0.000001) { $mafMismatch++ }
    }
}
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$rows | Select-Object -First 25 -Property @{n='assembly';e={'GRCh38'}},GIDB_ID,CHROM,POS,REF,ALT,SYMBOL,Existing_variation,Consequence,freq,AC,AN,NS,NS_GT,HOM_A1,HOM_A2,HET,@{n='AC_div_AN';e={if ($_.AN -gt 0) {$_.AC / $_.AN}}} |
    Export-Csv -NoTypeInformation -Encoding UTF8 -Path (Join-Path $OutDir 'dpyd_pilot.csv')
[pscustomobject]@{
    Count=$rows.Count; MinPos=($rows.POS | Measure-Object -Minimum).Minimum
    MaxPos=($rows.POS | Measure-Object -Maximum).Maximum
    UniqueIds=@($rows.GIDB_ID | Sort-Object -Unique).Count
    GroupFields=($response.results.DPYD.PSObject.Properties.Name -join ',')
    NS=($rows.NS | Sort-Object -Unique) -join ','
    AN=($rows.AN | Sort-Object -Unique) -join ','
    NS_GT_above_NS=$gtAbove; Genotype_AN_mismatches=$dent
    AC_vs_minor_genotype_mismatches=$acMismatch
    Freq_vs_AC_AN_mismatches=$altMismatch; Freq_vs_folded_AC_AN_mismatches=$mafMismatch
    GIDB_ID_mismatches=$idMismatch
} | Format-List
if ($rows.Count -ge 5000) { Write-Warning 'The DPYD gene response hit the 5,000-row cap.' }
foreach ($entry in $controls.GetEnumerator()) {
    $matches = @($rows | Where-Object { $_.GIDB_ID -eq $entry.Value })
    Write-Host "$($entry.Key) exact-allele matches in capped gene result: $($matches.Count)"
}
if ($CheckControls) {
    $windows = @('chr1:97450057-97450059','chr1:97579892-97579894')
    try {
        $locations = Invoke-Gidb @{type='location'; locations=$windows}
    } catch {
        throw "GI-DB location query failed: $_"
    }
    foreach ($entry in $controls.GetEnumerator()) {
        $hits = @($locations.results.PSObject.Properties.Value | ForEach-Object {
            $_.variants | Where-Object { $_.GIDB_ID -eq $entry.Value }
        })
        if ($hits.Count) { $hits | ConvertTo-Json -Depth 5 }
        else { Write-Host "$($entry.Key): no exact allele returned by the location query." }
    }
}
