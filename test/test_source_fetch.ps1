$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
[System.Net.ServicePointManager]::ServerCertificateValidationCallback = { $true }

function Get-Text {
    param([string]$Url)
    $resp = Invoke-WebRequest -Uri $Url -UseBasicParsing
    return $resp.Content
}

$sabioKnownEntryId = 53738
$sabioKnownUrl = "https://sabio.h-its.org/newSearch/index?entryID=$sabioKnownEntryId&viewBioschemasSingleEntry=true"
$sabioKnownHtml = Get-Text -Url $sabioKnownUrl

$sabioLocalEntryId = 12617
$sabioLocalUrl = "https://sabio.h-its.org/newSearch/index?entryID=$sabioLocalEntryId&viewBioschemasSingleEntry=true"
$sabioLocalHtml = ""
$sabioLocalError = ""
try {
    $sabioLocalHtml = Get-Text -Url $sabioLocalUrl
} catch {
    $sabioLocalError = $_.Exception.Message
}

$result = [ordered]@{
    sabio_known = [ordered]@{
        url = $sabioKnownUrl
        contains_pubmed = $sabioKnownHtml -match "pubmed"
        contains_citation = $sabioKnownHtml -match "citation"
        preview = $sabioKnownHtml.Substring(0, [Math]::Min(1000, $sabioKnownHtml.Length))
    }
    sabio_local = [ordered]@{
        url = $sabioLocalUrl
        success = [string]::IsNullOrEmpty($sabioLocalError)
        error = $sabioLocalError
        contains_pubmed = $sabioLocalHtml -match "pubmed"
        contains_citation = $sabioLocalHtml -match "citation"
        preview = $sabioLocalHtml.Substring(0, [Math]::Min(1000, $sabioLocalHtml.Length))
    }
}

$result | ConvertTo-Json -Depth 5
