from __future__ import annotations

import json
from collections import Counter

import build_skid_literature_completion as mod


skid_df = mod.load_skid_rows()
sabio_df = mod.read_csv_flexible(mod.SABIO_WIDE_PATH)
local_complete_index = mod.build_local_complete_index()
sabio_same_pmid_index = mod.build_sabio_same_pmid_index(sabio_df)
sabio_identity_substrate_index = mod.build_sabio_identity_substrate_index(sabio_df)

stats = Counter()
examples: list[dict] = []

for row in skid_df.to_dict(orient="records"):
    stats["rows"] += 1
    if not mod.clean_text(row.get("UniProt_ID")) or not mod.clean_text(row.get("Substrate_SMILES")):
        continue
    refs = mod.extract_reference_ids(row.get("References"))
    candidates = mod.collect_candidates_for_skid_row(
        row=row,
        row_pmids=refs["pmids"],
        sabio_same_pmid_index=sabio_same_pmid_index,
        sabio_identity_substrate_index=sabio_identity_substrate_index,
        local_complete_index=local_complete_index,
    )
    if candidates:
        stats["rows_with_candidates"] += 1
        modes = sorted({candidate["match_mode"] for candidate in candidates})
        for mode in modes:
            stats[f"mode:{mode}"] += 1
        if len(examples) < 50:
            examples.append(
                {
                    "entry_id": row.get("Entry_ID"),
                    "substrate": row.get("Substrate"),
                    "uniprot": row.get("UniProt_ID"),
                    "ec": row.get("EC_number"),
                    "pmids": refs["pmids"],
                    "modes": modes,
                    "candidate_count": len(candidates),
                    "candidates": candidates[:5],
                }
            )

print(json.dumps({"stats": stats, "examples": examples}, ensure_ascii=False, indent=2))
