from __future__ import annotations

import json

import build_skid_literature_completion as mod


target_entry = "SKiD_kcat_518"

skid_df = mod.load_skid_rows()
sabio_df = mod.read_csv_flexible(mod.SABIO_WIDE_PATH)
local_complete_index = mod.build_local_complete_index()
sabio_same_pmid_index = mod.build_sabio_same_pmid_index(sabio_df)
sabio_identity_substrate_index = mod.build_sabio_identity_substrate_index(sabio_df)

row = skid_df.loc[skid_df["Entry_ID"].astype(str).eq(target_entry)].fillna("").to_dict(orient="records")[0]
reference_ids = mod.extract_reference_ids(row.get("References"))
candidates = mod.collect_candidates_for_skid_row(
    row=row,
    row_pmids=reference_ids["pmids"],
    sabio_same_pmid_index=sabio_same_pmid_index,
    sabio_identity_substrate_index=sabio_identity_substrate_index,
    local_complete_index=local_complete_index,
)

payload = {
    "entry_id": target_entry,
    "substrate": row.get("Substrate"),
    "substrate_smiles": row.get("Substrate_SMILES"),
    "uniprot": row.get("UniProt_ID"),
    "ec": row.get("EC_number"),
    "reference_ids": reference_ids,
    "candidate_count": len(candidates),
    "candidates": candidates[:20],
    "identity_probe_keys": [
        (f"uniprot:{str(row.get('UniProt_ID', '')).strip().upper()}", mod.normalize_compound_name(row.get("Substrate"))),
        (f"ec:{str(row.get('EC_number', '')).strip()}", mod.normalize_compound_name(row.get("Substrate"))),
    ],
    "sabio_identity_hits_uniprot": sabio_identity_substrate_index.get(
        (f"uniprot:{str(row.get('UniProt_ID', '')).strip().upper()}", mod.normalize_compound_name(row.get("Substrate"))),
        [],
    )[:20],
    "sabio_identity_hits_ec": sabio_identity_substrate_index.get(
        (f"ec:{str(row.get('EC_number', '')).strip()}", mod.normalize_compound_name(row.get("Substrate"))),
        [],
    )[:20],
    "pubchem_probe": mod.pubchem_name_to_smiles("Coniferyl alcohol"),
}

print(json.dumps(payload, ensure_ascii=False, indent=2))
