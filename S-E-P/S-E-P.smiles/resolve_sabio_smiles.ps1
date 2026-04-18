param(
    [string]$InputCsv = "E:\data scraping\S-E-P\S-E-P.name\sabio_triplets_with_evidence.csv",
    [string]$OutputCsv = "E:\data scraping\S-E-P\S-E-P.smiles\sabio_triplets_with_evidence_smiles_2026-04-16.csv",
    [string]$CacheJson = "E:\data scraping\S-E-P\S-E-P.smiles\sabio_smiles_resolution_cache_2026-04-16.json",
    [string]$SummaryJson = "E:\data scraping\S-E-P\S-E-P.smiles\sabio_smiles_resolution_summary_2026-04-16.json",
    [int]$LimitNames = 0
)

$ErrorActionPreference = "Stop"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

function Test-SMILESLike {
    param([string]$Value)

    if ([string]::IsNullOrWhiteSpace($Value)) { return $false }
    if ($Value -match "\s") { return $false }
    if ($Value.Length -lt 2) { return $false }

    return $Value -match '^[A-Za-z0-9@\+\-\[\]\(\)\\\/=#$%\.\:\*]+$'
}

function Normalize-Name {
    param([string]$Value)

    if ($null -eq $Value) { return "" }

    $normalized = $Value.Trim()
    $normalized = $normalized -replace "\u2013", "-"
    $normalized = $normalized -replace "\u2014", "-"
    $normalized = $normalized -replace "\u2212", "-"
    $normalized = $normalized -replace "\s+", " "
    return $normalized
}

function Invoke-Json {
    param(
        [Parameter(Mandatory = $true)][string]$Url,
        [int]$Retries = 3,
        [int]$DelaySeconds = 2
    )

    for ($attempt = 1; $attempt -le $Retries; $attempt++) {
        try {
            return Invoke-RestMethod -Uri $Url -Headers @{ "User-Agent" = "Codex-SABIO-SMILES/1.0" }
        }
        catch {
            if ($attempt -eq $Retries) { throw }
            Start-Sleep -Seconds ($DelaySeconds * $attempt)
        }
    }
}

function Get-ChebiTerm {
    param([string]$ChebiIri)

    $encodedIri = [uri]::EscapeDataString($ChebiIri)
    $url = "https://www.ebi.ac.uk/ols4/api/ontologies/chebi/terms?iri=$encodedIri"
    $response = Invoke-Json -Url $url
    if ($response._embedded.terms.Count -gt 0) {
        return $response._embedded.terms[0]
    }

    return $null
}

function Get-MatchScore {
    param(
        [string]$QueryName,
        $Doc
    )

    $query = $QueryName.ToLowerInvariant()
    $label = ""
    if ($Doc.label) { $label = $Doc.label.ToLowerInvariant() }

    if ($label -eq $query) { return 100 }

    foreach ($syn in @($Doc.exact_synonyms) + @($Doc.related_synonyms)) {
        if ($null -eq $syn) { continue }
        $synLower = $syn.ToString().ToLowerInvariant()
        if ($synLower -eq $query) { return 95 }
    }

    if ($label.Contains($query)) { return 60 }

    foreach ($syn in @($Doc.exact_synonyms) + @($Doc.related_synonyms)) {
        if ($null -eq $syn) { continue }
        $synLower = $syn.ToString().ToLowerInvariant()
        if ($synLower.Contains($query)) { return 55 }
    }

    return 0
}

function Resolve-ViaChebi {
    param([string]$CompoundName)

    $query = [uri]::EscapeDataString($CompoundName)
    $url = "https://www.ebi.ac.uk/ols4/api/search?q=$query&ontology=chebi&exact=true&queryFields=label,synonym"
    $response = Invoke-Json -Url $url
    $docs = @($response.response.docs)

    if ($docs.Count -eq 0) {
        $url = "https://www.ebi.ac.uk/ols4/api/search?q=$query&ontology=chebi&queryFields=label,synonym"
        $response = Invoke-Json -Url $url
        $docs = @($response.response.docs | Select-Object -First 10)
    }

    $bestDoc = $null
    $bestScore = -1
    foreach ($doc in $docs) {
        $score = Get-MatchScore -QueryName $CompoundName -Doc $doc
        if ($score -gt $bestScore) {
            $bestScore = $score
            $bestDoc = $doc
        }
    }

    if ($null -eq $bestDoc -or $bestScore -lt 55) {
        return $null
    }

    $term = Get-ChebiTerm -ChebiIri $bestDoc.iri
    if ($null -eq $term) { return $null }

    $smiles = $null
    if ($term.annotation.smiles_string.Count -gt 0) {
        $smiles = $term.annotation.smiles_string[0]
    }

    if ([string]::IsNullOrWhiteSpace($smiles)) {
        return $null
    }

    $pmidUrl = ""
    if ($term.obo_xref) {
        $pubmedXref = @($term.obo_xref | Where-Object { $_.database -eq "pubmed" } | Select-Object -First 1)
        if ($pubmedXref.Count -gt 0 -and $pubmedXref[0].url) {
            $pmidUrl = $pubmedXref[0].url
        }
    }

    return [pscustomobject]@{
        resolved_smiles = $smiles
        source = "api"
        literature_path = ""
        match_iri = $bestDoc.iri
        match_label = $bestDoc.label
        support_path = $pmidUrl
        confidence = $bestScore
    }
}

function Find-SMILESInText {
    param([string]$Text)

    if ([string]::IsNullOrWhiteSpace($Text)) { return $null }

    $matches = [regex]::Matches($Text, '(?<![A-Za-z0-9])(?:[BCNOFPSIHKbcnofpsi@+\-\[\]\(\)\\\/=#$%\.]{6,})(?![A-Za-z0-9])')
    foreach ($m in $matches) {
        $candidate = $m.Value.Trim()
        if (Test-SMILESLike $candidate) {
            return $candidate
        }
    }

    return $null
}

function Resolve-ViaLiterature {
    param([string]$CompoundName)

    $queryText = '"' + $CompoundName.Replace('"', ' ') + '" SMILES'
    $query = [uri]::EscapeDataString($queryText)
    $url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=$query&format=json&pageSize=5"
    $response = Invoke-Json -Url $url
    $results = @($response.resultList.result)

    foreach ($result in $results) {
        if (-not $result.pmcid) { continue }

        try {
            $xmlUrl = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC/$($result.pmcid)/fullTextXML"
            $xmlText = Invoke-RestMethod -Uri $xmlUrl -Headers @{ "User-Agent" = "Codex-SABIO-SMILES/1.0" }
            $text = [string]$xmlText
            $smiles = Find-SMILESInText -Text $text
            if (-not [string]::IsNullOrWhiteSpace($smiles)) {
                return [pscustomobject]@{
                    resolved_smiles = $smiles
                    source = "literature"
                    literature_path = "https://pmc.ncbi.nlm.nih.gov/articles/$($result.pmcid)/"
                    match_iri = ""
                    match_label = $result.title
                    support_path = "https://pubmed.ncbi.nlm.nih.gov/$($result.pmid)/"
                    confidence = 40
                }
            }
        }
        catch {
            continue
        }
    }

    return $null
}

function ConvertTo-Hashtable {
    param($InputObject)

    if ($null -eq $InputObject) { return $null }

    if ($InputObject -is [System.Collections.IDictionary]) {
        $hash = @{}
        foreach ($key in $InputObject.Keys) {
            $hash[$key] = ConvertTo-Hashtable -InputObject $InputObject[$key]
        }
        return $hash
    }

    if ($InputObject -is [System.Collections.IEnumerable] -and -not ($InputObject -is [string])) {
        $list = New-Object System.Collections.ArrayList
        foreach ($item in $InputObject) {
            [void]$list.Add((ConvertTo-Hashtable -InputObject $item))
        }
        return $list
    }

    if ($InputObject.PSObject -and $InputObject.PSObject.Properties.Count -gt 0) {
        $hash = @{}
        foreach ($prop in $InputObject.PSObject.Properties) {
            $hash[$prop.Name] = ConvertTo-Hashtable -InputObject $prop.Value
        }
        return $hash
    }

    return $InputObject
}

if (Test-Path -LiteralPath $CacheJson) {
    $cacheRaw = Get-Content -LiteralPath $CacheJson -Raw -Encoding UTF8
    if ([string]::IsNullOrWhiteSpace($cacheRaw)) {
        $cacheData = @{}
    }
    else {
        $cacheData = ConvertTo-Hashtable -InputObject (ConvertFrom-Json $cacheRaw)
    }
}
else {
    $cacheData = @{}
}

$rows = Import-Csv -LiteralPath $InputCsv
$allValues = @()
foreach ($row in $rows) {
    if ($row.substrate_smiles) { $allValues += $row.substrate_smiles }
    if ($row.product_smiles) { $allValues += $row.product_smiles }
}

$uniqueNames = @(
    $allValues |
    Where-Object { $_ -and $_.Trim() -ne "" } |
    ForEach-Object { Normalize-Name $_ } |
    Sort-Object -Unique |
    Where-Object { -not (Test-SMILESLike $_) }
)

if ($LimitNames -gt 0) {
    $uniqueNames = @($uniqueNames | Select-Object -First $LimitNames)
}

$processed = 0
foreach ($compoundName in $uniqueNames) {
    if ($cacheData.ContainsKey($compoundName)) {
        $processed++
        continue
    }

    Write-Host ("[{0}/{1}] Resolving {2}" -f ($processed + 1), $uniqueNames.Count, $compoundName)

    $resolved = Resolve-ViaChebi -CompoundName $compoundName
    if ($null -eq $resolved) {
        $resolved = Resolve-ViaLiterature -CompoundName $compoundName
    }

    if ($null -eq $resolved) {
        $resolved = [pscustomobject]@{
            resolved_smiles = ""
            source = "not_found"
            literature_path = ""
            match_iri = ""
            match_label = ""
            support_path = ""
            confidence = 0
        }
    }

    $cacheData[$compoundName] = @{
        resolved_smiles = $resolved.resolved_smiles
        source = $resolved.source
        literature_path = $resolved.literature_path
        match_iri = $resolved.match_iri
        match_label = $resolved.match_label
        support_path = $resolved.support_path
        confidence = $resolved.confidence
    }

    $processed++

    if (($processed % 25) -eq 0) {
        $cacheData | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $CacheJson -Encoding UTF8
    }
}

$cacheData | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $CacheJson -Encoding UTF8

$outputRows = New-Object System.Collections.Generic.List[object]
$cellCounts = @{
    api = 0
    literature = 0
    not_found = 0
    preexisting_smiles = 0
}

foreach ($row in $rows) {
    $newRow = [ordered]@{}
    foreach ($property in $row.PSObject.Properties.Name) {
        $newRow[$property] = $row.$property
    }

    $substrateOriginal = Normalize-Name $row.substrate_smiles
    $productOriginal = Normalize-Name $row.product_smiles
    $substrateLiterature = ""
    $productLiterature = ""

    if (Test-SMILESLike $substrateOriginal) {
        $cellCounts.preexisting_smiles++
    }
    elseif ($cacheData.ContainsKey($substrateOriginal)) {
        $entry = $cacheData[$substrateOriginal]
        switch ($entry.source) {
            "api" {
                $newRow["substrate_smiles"] = $entry.resolved_smiles
                $cellCounts.api++
            }
            "literature" {
                $newRow["substrate_smiles"] = $entry.resolved_smiles
                $substrateLiterature = $entry.literature_path
                $cellCounts.literature++
            }
            default {
                $cellCounts.not_found++
            }
        }
    }

    if (Test-SMILESLike $productOriginal) {
        $cellCounts.preexisting_smiles++
    }
    elseif ($cacheData.ContainsKey($productOriginal)) {
        $entry = $cacheData[$productOriginal]
        switch ($entry.source) {
            "api" {
                $newRow["product_smiles"] = $entry.resolved_smiles
                $cellCounts.api++
            }
            "literature" {
                $newRow["product_smiles"] = $entry.resolved_smiles
                $productLiterature = $entry.literature_path
                $cellCounts.literature++
            }
            default {
                $cellCounts.not_found++
            }
        }
    }

    $combinedLiterature = @($substrateLiterature, $productLiterature) | Where-Object { $_ -and $_.Trim() -ne "" } | Sort-Object -Unique
    if ($combinedLiterature.Count -gt 0) {
        $newRow["literature_path"] = ($combinedLiterature -join " | ")
    }
    elseif (-not $newRow.Contains("literature_path")) {
        $newRow["literature_path"] = ""
    }

    $outputRows.Add([pscustomobject]$newRow)
}

$outputRows | Export-Csv -LiteralPath $OutputCsv -NoTypeInformation -Encoding UTF8

$uniqueCountSummary = @{
    api = @($cacheData.Keys | Where-Object { $cacheData[$_].source -eq "api" }).Count
    literature = @($cacheData.Keys | Where-Object { $cacheData[$_].source -eq "literature" }).Count
    not_found = @($cacheData.Keys | Where-Object { $cacheData[$_].source -eq "not_found" }).Count
    total_name_like = $uniqueNames.Count
}

$summary = [ordered]@{
    input_csv = $InputCsv
    output_csv = $OutputCsv
    cache_json = $CacheJson
    unique_name_compounds = $uniqueCountSummary
    cell_counts = $cellCounts
    timestamp = (Get-Date).ToString("s")
}

$summary | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $SummaryJson -Encoding UTF8
Write-Host "Done. Output: $OutputCsv"
