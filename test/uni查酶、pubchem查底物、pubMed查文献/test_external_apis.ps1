$ErrorActionPreference = "Stop"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$uni = Invoke-RestMethod -Uri "https://rest.uniprot.org/uniprotkb/search?query=accession:P48500&fields=accession,protein_name,sequence,ec&format=json&size=1"
$pubchem = Invoke-RestMethod -Uri "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/glycerone%20phosphate/property/CanonicalSMILES/JSON"
$pubmed = Invoke-RestMethod -Uri "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=12962477&retmode=json"

[ordered]@{
    uniprot_accession = $uni.results[0].primaryAccession
    uniprot_sequence_length = $uni.results[0].sequence.length
    pubchem_smiles = $pubchem.PropertyTable.Properties[0].CanonicalSMILES
    pubmed_title = $pubmed.result."12962477".title
} | ConvertTo-Json -Depth 5
