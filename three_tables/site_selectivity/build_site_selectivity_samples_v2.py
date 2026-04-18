#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import rdFMCS


REACTION_FILE = "reaction_linkage_enriched.csv"
ENZYME_FILE = "enzyme_registry.csv"
REACTION_EXPANDED = "reaction_linkage_expanded.csv"
OUTPUT_FILE = "site_selectivity_samples_v2.csv"

PROGRESS_EVERY = 5000
MCS_TIMEOUT_SEC = 2


def _norm(v: Any) -> str:
    if v is None:
        return ""
    s = str(v).strip()
    if s.lower() in {"", "nan", "none", "null"}:
        return ""
    return s


def _ensure_required_columns(df: pd.DataFrame, required: List[str], name: str) -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise RuntimeError(f"{name} missing required columns: {missing}")


def _split_clean_ids(raw: Any) -> List[str]:
    parts = str(raw).split(";")
    cleaned: List[str] = []
    seen = set()
    for p in parts:
        x = _norm(p)
        if not x:
            continue
        if x not in seen:
            seen.add(x)
            cleaned.append(x)
    return cleaned


def _find_true_site_and_candidates_with_reason(
    substrate_smiles: str,
    product_smiles: str,
) -> Tuple[Optional[Tuple[int, List[int]]], str]:
    mol_s = Chem.MolFromSmiles(substrate_smiles)
    mol_p = Chem.MolFromSmiles(product_smiles)
    if mol_s is None or mol_p is None:
        return None, "fail_smiles_parse"

    mcs = rdFMCS.FindMCS(
        [mol_s, mol_p],
        timeout=MCS_TIMEOUT_SEC,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
    )
    if mcs is None or mcs.canceled or mcs.numAtoms <= 0:
        return None, "fail_mcs"

    mcs_smarts = _norm(getattr(mcs, "smartsString", ""))
    if not mcs_smarts:
        return None, "fail_mcs"

    mcs_query = Chem.MolFromSmarts(mcs_smarts)
    if mcs_query is None:
        return None, "fail_mcs"

    match_s = mol_s.GetSubstructMatch(mcs_query)
    if not match_s:
        return None, "fail_mcs"

    matched_set = set(match_s)
    all_atoms = set(range(mol_s.GetNumAtoms()))
    changed_atoms = sorted(list(all_atoms - matched_set))
    if not changed_atoms:
        return None, "fail_no_change"

    true_site = int(changed_atoms[0])
    if true_site < 0 or true_site >= mol_s.GetNumAtoms():
        return None, "fail_mcs"

    true_atom = mol_s.GetAtomWithIdx(true_site)

    candidate_sites: List[int] = []
    for idx in range(mol_s.GetNumAtoms()):
        atom = mol_s.GetAtomWithIdx(idx)
        if (
            atom.GetAtomicNum() == true_atom.GetAtomicNum()
            and atom.GetIsAromatic() == true_atom.GetIsAromatic()
        ):
            candidate_sites.append(int(idx))

    if len(candidate_sites) < 2:
        return None, "fail_candidate_lt2"
    if true_site not in candidate_sites:
        return None, "fail_true_not_in_candidate"

    return (true_site, candidate_sites), "success"


def build_reaction_expanded() -> pd.DataFrame:
    reaction_df = pd.read_csv(REACTION_FILE, dtype=str, keep_default_na=False)
    _ensure_required_columns(
        reaction_df,
        ["enzyme_registry_id", "substrate_smiles", "product_smiles", "reaction"],
        "reaction_linkage_enriched",
    )

    raw_rows = len(reaction_df)
    reaction_df = reaction_df.copy()
    reaction_df["enzyme_registry_id"] = reaction_df["enzyme_registry_id"].map(_split_clean_ids)
    reaction_df = reaction_df[reaction_df["enzyme_registry_id"].map(len) > 0].copy()
    expanded_df = reaction_df.explode("enzyme_registry_id", ignore_index=True)
    expanded_df["enzyme_registry_id"] = expanded_df["enzyme_registry_id"].map(_norm)
    expanded_df = expanded_df[expanded_df["enzyme_registry_id"] != ""].copy()

    expanded_rows = len(expanded_df)
    avg_enzymes_per_reaction = float(expanded_rows / raw_rows) if raw_rows > 0 else 0.0

    print(f"原始行数: {raw_rows}")
    print(f"expanded 后行数: {expanded_rows}")
    print(f"平均每条 reaction 的 enzyme 数: {avg_enzymes_per_reaction:.4f}")

    assert (~expanded_df["enzyme_registry_id"].str.contains(";", regex=False)).all(), "enzyme_registry_id still contains ';'"
    assert (expanded_df["enzyme_registry_id"].str.strip() != "").all(), "enzyme_registry_id has empty values"

    expanded_df.to_csv(REACTION_EXPANDED, index=False)
    print(f"saved: {REACTION_EXPANDED}")

    return expanded_df


def build_enzyme_lookup() -> Dict[str, Dict[str, str]]:
    enzyme_df = pd.read_csv(ENZYME_FILE, dtype=str, keep_default_na=False)
    _ensure_required_columns(enzyme_df, ["enzyme_registry_id", "sequence", "uniprot_primary"], "enzyme_registry")

    enzyme_lookup_df = (
        enzyme_df[["enzyme_registry_id", "sequence", "uniprot_primary"]]
        .copy()
        .assign(enzyme_registry_id=lambda d: d["enzyme_registry_id"].map(_norm))
    )
    enzyme_lookup_df = enzyme_lookup_df[enzyme_lookup_df["enzyme_registry_id"] != ""]
    enzyme_lookup_df = enzyme_lookup_df.drop_duplicates(subset=["enzyme_registry_id"], keep="first")

    enzyme_dict: Dict[str, Dict[str, str]] = {}
    for _, row in enzyme_lookup_df.iterrows():
        k = _norm(row["enzyme_registry_id"])
        enzyme_dict[k] = {
            "sequence": _norm(row["sequence"]),
            "uniprot_primary": _norm(row["uniprot_primary"]),
        }

    return enzyme_dict


def rebuild_site_samples(expanded_df: pd.DataFrame, enzyme_dict: Dict[str, Dict[str, str]]) -> pd.DataFrame:
    RDLogger.DisableLog("rdApp.warning")

    rows: List[Dict[str, Any]] = []
    site_cache: Dict[Tuple[str, str], Tuple[Optional[Tuple[int, List[int]]], str]] = {}

    total_input = len(expanded_df)
    filtered_out = 0

    for i, row in expanded_df.iterrows():
        processed = i + 1
        if processed % PROGRESS_EVERY == 0:
            print(f"processed {processed} rows, valid {len(rows)}")

        enzyme_registry_id = _norm(row.get("enzyme_registry_id", ""))
        substrate_smiles = _norm(row.get("substrate_smiles", ""))
        product_smiles = _norm(row.get("product_smiles", ""))
        reaction = _norm(row.get("reaction", ""))

        if not enzyme_registry_id or not substrate_smiles or not product_smiles:
            filtered_out += 1
            continue

        cache_key = (substrate_smiles, product_smiles)
        if cache_key not in site_cache:
            site_cache[cache_key] = _find_true_site_and_candidates_with_reason(substrate_smiles, product_smiles)
        site_info, _reason = site_cache[cache_key]

        if site_info is None:
            filtered_out += 1
            continue

        true_site, candidate_sites = site_info
        if len(candidate_sites) < 2:
            filtered_out += 1
            continue
        if true_site not in candidate_sites:
            filtered_out += 1
            continue

        e = enzyme_dict.get(enzyme_registry_id, {"sequence": "", "uniprot_primary": ""})
        sequence = _norm(e.get("sequence", ""))
        uniprot_primary = _norm(e.get("uniprot_primary", ""))
        has_sequence = 1 if sequence else 0

        rows.append(
            {
                "enzyme_registry_id": enzyme_registry_id,
                "reaction": reaction,
                "substrate_smiles": substrate_smiles,
                "product_smiles": product_smiles,
                "candidate_sites": ";".join(str(x) for x in candidate_sites),
                "true_site": int(true_site),
                "n_candidates": int(len(candidate_sites)),
                "sequence": sequence,
                "uniprot_primary": uniprot_primary,
                "has_sequence": int(has_sequence),
            }
        )

    out_df = pd.DataFrame(
        rows,
        columns=[
            "enzyme_registry_id",
            "reaction",
            "substrate_smiles",
            "product_smiles",
            "candidate_sites",
            "true_site",
            "n_candidates",
            "sequence",
            "uniprot_primary",
            "has_sequence",
        ],
    )

    avg_n_candidates = float(out_df["n_candidates"].mean()) if len(out_df) > 0 else 0.0

    print(f"total_input: {total_input}")
    print(f"valid_samples: {len(out_df)}")
    print(f"filtered_out: {filtered_out}")
    print(f"avg_n_candidates: {avg_n_candidates:.4f}")

    return out_df


def run_consistency_checks(df: pd.DataFrame) -> None:
    assert (~df["enzyme_registry_id"].astype(str).str.contains(";", regex=False)).all(), "enzyme_registry_id contains ';'"

    sequence_is_nonempty = df["sequence"].astype(str).str.len() > 0
    has_sequence_flag = pd.to_numeric(df["has_sequence"], errors="coerce").fillna(0).astype(int)
    assert ((sequence_is_nonempty & (has_sequence_flag == 1)) | (~sequence_is_nonempty & (has_sequence_flag == 0))).all(), "sequence and has_sequence inconsistent"

    for _, row in df.iterrows():
        cands = [x.strip() for x in str(row["candidate_sites"]).split(";") if x.strip() != ""]
        cand_ints = [int(x) for x in cands]
        assert len(cand_ints) >= 2, "candidate_sites length < 2"
        true_site = int(row["true_site"])
        assert true_site in cand_ints, "true_site not in candidate_sites"


def print_old_vs_new() -> None:
    old_path = Path("site_selectivity_samples.csv")
    new_path = Path(OUTPUT_FILE)
    if old_path.exists() and new_path.exists():
        old_df = pd.read_csv(old_path, dtype=str, keep_default_na=False)
        new_df = pd.read_csv(new_path, dtype=str, keep_default_na=False)
        print(f"old_valid_samples vs new_valid_samples: {len(old_df)} vs {len(new_df)}")


def main() -> None:
    print("[info] Step 1-3: expand reaction_linkage by enzyme_registry_id")
    expanded_df = build_reaction_expanded()

    print("[info] Step 4: build enzyme lookup")
    enzyme_dict = build_enzyme_lookup()

    print("[info] Step 5-8: rebuild site_selectivity samples")
    out_df = rebuild_site_samples(expanded_df, enzyme_dict)

    print("[info] Step 9: run key consistency checks")
    run_consistency_checks(out_df)

    print("[info] Step 10: save output")
    out_df.to_csv(OUTPUT_FILE, index=False)
    print(f"saved: {OUTPUT_FILE}")

    print_old_vs_new()


if __name__ == "__main__":
    main()
