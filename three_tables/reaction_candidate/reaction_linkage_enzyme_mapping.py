#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
from typing import Any, Dict, List, Optional

import pandas as pd


REACTION_LINKAGE_PRE_FILE = "reaction_linkage_pre.csv"
ENZYME_REGISTRY_FILE = "enzyme_registry.csv"
OUTPUT_FILE = "reaction_linkage.csv"
DROP_UNMATCHED = False  # True: drop unmatched, False: keep weak rows


def info(msg: str) -> None:
    print(f"[info] {msg}")


def parse_semicolon_values(value: Any) -> List[str]:
    s = str(value or "").strip()
    if not s:
        return []
    return [x.strip() for x in s.split(";") if x.strip()]


def build_indices(enzyme_df: pd.DataFrame) -> Dict[str, Dict[str, List[Dict[str, str]]]]:
    by_uniprot: Dict[str, List[Dict[str, str]]] = {}
    by_ec: Dict[str, List[Dict[str, str]]] = {}

    for row in enzyme_df.itertuples(index=False):
        r = row._asdict()
        rec = {
            "enzyme_registry_id": str(r.get("enzyme_registry_id", "") or "").strip(),
            "uniprot_primary": str(r.get("uniprot_primary", "") or "").strip(),
            "ecnumber_raw": str(r.get("ecnumber_raw", "") or "").strip(),
            "review_status": str(r.get("review_status", "") or "").strip().lower(),
        }

        uni = rec["uniprot_primary"]
        if uni:
            by_uniprot.setdefault(uni, []).append(rec)

        for ec in parse_semicolon_values(rec["ecnumber_raw"]):
            by_ec.setdefault(ec, []).append(rec)

    return {"by_uniprot": by_uniprot, "by_ec": by_ec}


def select_best_candidate(candidates: List[Dict[str, str]]) -> Optional[Dict[str, str]]:
    if not candidates:
        return None

    reviewed = [c for c in candidates if c.get("review_status") == "reviewed"]
    if reviewed:
        return reviewed[0]
    return candidates[0]


def map_to_enzyme_registry(ec: str, uniprot: str, idx: Dict[str, Dict[str, List[Dict[str, str]]]]) -> Optional[Dict[str, str]]:
    by_uniprot = idx["by_uniprot"]
    by_ec = idx["by_ec"]

    uni_list = parse_semicolon_values(uniprot)
    ec_list = parse_semicolon_values(ec)

    # Strategy 1: UniProt match first
    for uni in uni_list:
        if uni in by_uniprot:
            best = select_best_candidate(by_uniprot[uni])
            if best:
                return best

    # Strategy 2: EC match
    ec_candidates: List[Dict[str, str]] = []
    for e in ec_list:
        ec_candidates.extend(by_ec.get(e, []))
    if ec_candidates:
        return select_best_candidate(ec_candidates)

    return None


def main() -> None:
    if not os.path.exists(REACTION_LINKAGE_PRE_FILE):
        raise FileNotFoundError(f"Input file not found: {REACTION_LINKAGE_PRE_FILE}")
    if not os.path.exists(ENZYME_REGISTRY_FILE):
        raise FileNotFoundError(f"Input file not found: {ENZYME_REGISTRY_FILE}")

    reaction_df = pd.read_csv(REACTION_LINKAGE_PRE_FILE, dtype=str, keep_default_na=False)
    enzyme_df = pd.read_csv(ENZYME_REGISTRY_FILE, dtype=str, keep_default_na=False)

    idx = build_indices(enzyme_df)

    mapped_rows: List[Dict[str, str]] = []
    total = len(reaction_df)
    success = 0
    unmatched = 0

    for row in reaction_df.itertuples(index=False):
        r = row._asdict()
        ec = str(r.get("ec", "") or "").strip()
        uniprot = str(r.get("uniprot", "") or "").strip()

        candidate = map_to_enzyme_registry(ec, uniprot, idx)

        out = {k: str(v) for k, v in r.items()}
        if candidate is None:
            unmatched += 1
            if DROP_UNMATCHED:
                continue
            out["enzyme_registry_id"] = ""
            out["mapping_status"] = "weak"
        else:
            success += 1
            out["enzyme_registry_id"] = candidate["enzyme_registry_id"]
            out["mapping_status"] = "matched"

        mapped_rows.append(out)

    out_df = pd.DataFrame(mapped_rows)
    out_df.to_csv(OUTPUT_FILE, index=False, encoding="utf-8")

    info(f"Output file: {OUTPUT_FILE}")
    info(f"Total rows: {total}")
    info(f"Matched rows: {success}")
    info(f"Unmatched rows: {unmatched}")


if __name__ == "__main__":
    main()
