param([string]$InputDir = (Join-Path (Split-Path $PSScriptRoot) 'local/dpyd_inputs'), [switch]$Offline)
$ErrorActionPreference = 'Stop'
New-Item -ItemType Directory -Force $InputDir | Out-Null
$ena = 'https://www.ebi.ac.uk/ena/portal/api/filereport'
$ensembl = 'https://rest.ensembl.org/variation/human'
$snaptron = 'https://snaptron.cs.jhu.edu/srav3h'
$inputs = [ordered]@{
    'mage.tsv' = "${ena}?accession=PRJNA851328&result=read_run&fields=run_accession,sample_alias,sample_title&format=tsv"
    'geuvadis.tsv' = "${ena}?accession=PRJEB3366&result=read_run&fields=run_accession,sample_alias,sample_title&format=tsv"
    'rs3918290.json' = "$ensembl/rs3918290?genotypes=1;content-type=application/json"
    'rs75017182.json' = "$ensembl/rs75017182?genotypes=1;content-type=application/json"
    'outgoing.tsv' = "$snaptron/snaptron?regions=chr1%3A97573971-97579893&exact=1"
}
function Save-Source([string]$Name, [string]$Url) {
    $path = Join-Path $InputDir $Name
    if (!$Offline) {
        Invoke-WebRequest -UseBasicParsing -Uri $Url -TimeoutSec 45 -OutFile $path
    }
    if (!(Test-Path -LiteralPath $path)) { throw "Missing input $path" }
    $path
}
$paths = @{}
foreach ($entry in $inputs.GetEnumerator()) { $paths[$entry.Key] = Save-Source $entry.Key $entry.Value }
$mage = @(Import-Csv $paths['mage.tsv'] -Delimiter "`t" | Where-Object {
    $_.run_accession -notin 'SRR19762530','SRR19762653'
})
$geu = @(Import-Csv $paths['geuvadis.tsv'] -Delimiter "`t")
$mageDonors = @($mage.sample_alias | Sort-Object -Unique)
$geuDonors = @($geu.sample_title | Sort-Object -Unique)
$mageOnly = @($mageDonors | Where-Object { $_ -notin $geuDonors })
$targets = [ordered]@{rs3918290='T'; rs75017182='C'}
$cohortSummary = foreach ($entry in $targets.GetEnumerator()) {
    $record = Get-Content -Raw $paths["$($entry.Key).json"] | ConvertFrom-Json
    $calls = @($record.genotypes | Where-Object {$_.sample -like '1000GENOMES:phase_3:*'})
    if ($calls.Count -eq 0) { throw "Missing Phase 3 genotypes for $($entry.Key)" }
    $called = @($calls | ForEach-Object { ($_.sample -split ':')[-1] } | Sort-Object -Unique)
    $carriers = @($calls | Where-Object {
        ($_.genotype -split '[|/]') -contains $entry.Value
    } | ForEach-Object { ($_.sample -split ':')[-1] } | Sort-Object -Unique)
    [pscustomobject]@{
        rsid = $entry.Key
        alt = $entry.Value
        mageDonors = $mageDonors.Count
        geuvadisDonors = $geuDonors.Count
        mageOnlyDonors = $mageOnly.Count
        mageDonorsWithPhase3Record = @($called | Where-Object { $_ -in $mageDonors }).Count
        mageCarriers = @($carriers | Where-Object { $_ -in $mageDonors }).Count
        mageOnlyCarriers = @($carriers | Where-Object { $_ -in $mageOnly }).Count
        geuvadisCarriers = @($carriers | Where-Object { $_ -in $geuDonors }).Count
    }
}
$cohortSummary | ConvertTo-Csv -NoTypeInformation
$outgoing = @(Import-Csv $paths['outgoing.tsv'] -Delimiter "`t" | Where-Object {
    $_.chromosome -eq 'chr1' -and $_.start -eq '97573971' -and $_.end -eq '97579893'
})
if ($outgoing.Count -ne 1) { throw 'Expected one exact outgoing junction in the index response.' }
$ids = @(($outgoing[0].samples -split ',') | Where-Object { $_ } | ForEach-Object { ($_ -split ':')[0] })
$encodedIds = [Uri]::EscapeDataString(($ids -join ','))
$samplePath = Save-Source 'outgoing-samples.tsv' "$snaptron/samples?ids=$encodedIds"
$sampleRows = @(Import-Csv $samplePath -Delimiter "`t")
if (@($ids | Where-Object { $_ -notin $sampleRows.rail_id }).Count -gt 0) { throw 'Incomplete index sample lookup.' }
[pscustomobject]@{
    exactOutgoingIndexSamples = $ids.Count
    indexedReads = $outgoing[0].coverage_sum
    geuvadisRuns = @($sampleRows | Where-Object { $_.run_acc -in $geu.run_accession }).Count
    mageRuns = @($sampleRows | Where-Object { $_.run_acc -in $mage.run_accession }).Count
} | ConvertTo-Json
