$ErrorActionPreference = "Stop"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$candidates = @(
    [ordered]@{
        sabio_reaction_id = "2898"
        substrate_name = "2-Acetolactate"
        substrate_synonyms = @("2-Acetolactate", "2-acetolactate")
        product_name = "3-Hydroxy-3-methyl-2-oxobutanoate"
        product_synonyms = @("3-Hydroxy-3-methyl-2-oxobutanoate", "2,3-dihydroxy-3-methylbutanoate")
        enzyme_name = "ketol-acid reductoisomerase"
        ec_number = "1.1.1.86"
        uniprot = "P05793"
        pmid = "9015391"
    },
    [ordered]@{
        sabio_reaction_id = "1349"
        substrate_name = "Maleate"
        substrate_synonyms = @("Maleate", "maleic acid")
        product_name = "Fumarate"
        product_synonyms = @("Fumarate", "fumaric acid")
        enzyme_name = "maleate isomerase"
        ec_number = "5.2.1.1"
        uniprot = "O24766"
        pmid = "9345272"
    },
    [ordered]@{
        sabio_reaction_id = "1696"
        substrate_name = "D-Arabinose 5-phosphate"
        substrate_synonyms = @("D-Arabinose 5-phosphate", "arabinose 5-phosphate")
        product_name = "D-Ribulose 5-phosphate"
        product_synonyms = @("D-Ribulose 5-phosphate", "ribulose 5-phosphate")
        enzyme_name = "arabinose-5-phosphate isomerase"
        ec_number = "5.3.1.13"
        uniprot = "Q5NGP7"
        pmid = "21236668"
    },
    [ordered]@{
        sabio_reaction_id = "62"
        substrate_name = "D-Ribulose 5-phosphate"
        substrate_synonyms = @("D-Ribulose 5-phosphate", "ribulose 5-phosphate")
        product_name = "D-Xylulose 5-phosphate"
        product_synonyms = @("D-Xylulose 5-phosphate", "xylulose 5-phosphate")
        enzyme_name = "ribulose-phosphate 3-epimerase"
        ec_number = "5.1.3.1"
        uniprot = "Q43157"
        pmid = "9523694"
    }
)

function Invoke-Json {
    param([string]$Uri)
    return Invoke-RestMethod -Uri $Uri -Method Get -Headers @{ "User-Agent" = "Codex reaction builder" }
}

function Get-CanonicalSmilesFromPubChem {
    param([string[]]$Names)
    foreach ($name in $Names) {
        $encoded = [System.Uri]::EscapeDataString($name)
        $uri = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$encoded/property/CanonicalSMILES/JSON"
        try {
            $json = Invoke-Json -Uri $uri
            $smiles = $json.PropertyTable.Properties[0].CanonicalSMILES
            if ($smiles) { return $smiles }
        } catch {
        }
    }
    return ""
}

function Get-UniprotRecord {
    param([string]$Accession)
    $uri = "https://rest.uniprot.org/uniprotkb/$Accession.json"
    $json = Invoke-Json -Uri $uri
    $proteinName = ""
    if ($json.proteinDescription.recommendedName.fullName.value) {
        $proteinName = [string]$json.proteinDescription.recommendedName.fullName.value
    }
    return [ordered]@{
        accession = $json.primaryAccession
        sequence = [string]$json.sequence.value
        protein_name = $proteinName
    }
}

function Get-PaperUrl {
    param([string]$Pmid)
    $uri = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=$Pmid&retmode=xml"
    $xml = Invoke-WebRequest -Uri $uri -Headers @{ "User-Agent" = "Codex reaction builder" }
    [xml]$doc = $xml.Content
    $ids = $doc.PubmedArticleSet.PubmedArticle.PubmedData.ArticleIdList.ArticleId
    foreach ($idNode in $ids) {
        if ($idNode.IdType -eq "doi" -and $idNode.'#text') {
            return "https://doi.org/" + $idNode.'#text'
        }
    }
    return "https://pubmed.ncbi.nlm.nih.gov/$Pmid/"
}

$resolved = New-Object System.Collections.Generic.List[object]
$unresolved = New-Object System.Collections.Generic.List[object]

foreach ($candidate in $candidates) {
    try {
        $substrateSmiles = Get-CanonicalSmilesFromPubChem -Names $candidate.substrate_synonyms
        $productSmiles = Get-CanonicalSmilesFromPubChem -Names $candidate.product_synonyms
        $uniprot = Get-UniprotRecord -Accession $candidate.uniprot
        $paperUrl = Get-PaperUrl -Pmid $candidate.pmid

        if (-not $substrateSmiles) { throw "substrate_smiles_not_found" }
        if (-not $productSmiles) { throw "product_smiles_not_found" }
        if (-not $uniprot.sequence) { throw "enzyme_sequence_not_found" }
        if (-not $paperUrl) { throw "paper_url_not_found" }

        $resolved.Add([pscustomobject]@{
            substrate_name = $candidate.substrate_name
            substrate_smiles = $substrateSmiles
            enzyme_name = if ($uniprot.protein_name) { $uniprot.protein_name } else { $candidate.enzyme_name }
            ec_number = $candidate.ec_number
            enzyme_sequence = $uniprot.sequence
            product_name = $candidate.product_name
            product_smiles = $productSmiles
            source_paper_url = $paperUrl
            data_source = "SABIO"
            sabio_reaction_id = $candidate.sabio_reaction_id
            uniprot = $candidate.uniprot
        })
    } catch {
        $unresolved.Add([pscustomobject]@{
            sabio_reaction_id = $candidate.sabio_reaction_id
            uniprot = $candidate.uniprot
            substrate_name = $candidate.substrate_name
            product_name = $candidate.product_name
            reason = $_.Exception.Message
        })
    }
}

[ordered]@{
    resolved = $resolved
    unresolved = $unresolved
} | ConvertTo-Json -Depth 6
