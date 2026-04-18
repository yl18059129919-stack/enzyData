#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import json
from typing import Dict, List, Optional, Tuple

import pandas as pd
from rdkit import RDLogger

import build_site_selectivity_samples as m


# Use full diagnosis by default.
MAX_ROWS_OVERRIDE = None
OUTPUT_JSON = "C:/Users/YangLu/site_selectivity_breakdown.json"


def main() -> None:
    RDLogger.DisableLog("rdApp.warning")
    reaction_df = pd.read_csv(m.REACTION_FILE, dtype=str, keep_default_na=False)
    if MAX_ROWS_OVERRIDE is not None:
        reaction_df = reaction_df.head(int(MAX_ROWS_OVERRIDE)).copy()

    total_input = len(reaction_df)

    fail_smiles_parse = 0
    fail_mcs = 0
    fail_no_change = 0
    fail_candidate_lt2 = 0
    fail_true_not_in_candidate = 0
    success = 0

    cache: Dict[Tuple[str, str], Tuple[Optional[Tuple[int, List[int]]], str]] = {}

    for _, row in reaction_df.iterrows():
        substrate_smiles = m._norm(row.get("substrate_smiles", ""))
        product_smiles = m._norm(row.get("product_smiles", ""))

        if not substrate_smiles or not product_smiles:
            fail_smiles_parse += 1
            continue

        key = (substrate_smiles, product_smiles)
        if key not in cache:
            cache[key] = m._find_true_site_and_candidates_with_reason(substrate_smiles, product_smiles)

        site_info, reason = cache[key]

        if reason == "fail_smiles_parse":
            fail_smiles_parse += 1
        elif reason == "fail_mcs":
            fail_mcs += 1
        elif reason == "fail_no_change":
            fail_no_change += 1
        elif reason == "fail_candidate_lt2":
            fail_candidate_lt2 += 1
        elif reason == "fail_true_not_in_candidate":
            fail_true_not_in_candidate += 1
        elif reason == "success" and site_info is not None:
            success += 1
        else:
            fail_mcs += 1

    filtered_out = total_input - success
    result = {
        "total_input": int(total_input),
        "valid_samples": int(success),
        "filtered_out": int(filtered_out),
        "fail_smiles_parse": int(fail_smiles_parse),
        "fail_mcs": int(fail_mcs),
        "fail_no_change": int(fail_no_change),
        "fail_candidate_lt2": int(fail_candidate_lt2),
        "fail_true_not_in_candidate": int(fail_true_not_in_candidate),
        "success": int(success),
    }

    with open(OUTPUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)

    print("breakdown_json_written", OUTPUT_JSON)


if __name__ == "__main__":
    main()
