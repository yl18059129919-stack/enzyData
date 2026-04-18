#!/usr/bin/env python3

from __future__ import annotations

import csv
import shutil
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

MCS_TIMEOUT_SEC = 2
PROGRESS_EVERY = 5000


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


def _split_ids(raw: Any) -> List[str]:
    txt = _norm(raw)
    if not txt:
        return []
    parts = [p.strip() for p in txt.split(";")]
    parts = [p for p in parts if p and p.lower() != "nan"]
    return sorted(set(parts))


def _find_true_site_and_candidates(substrate_smiles: str, product_smiles: str) -> Optional[Tuple[int, List[int]]]:
    mol_s = Chem.MolFromSmiles(substrate_smiles)
    mol_p = Chem.MolFromSmiles(product_smiles)
    if mol_s is None or mol_p is None:
        return None

    mcs = rdFMCS.FindMCS(
        [mol_s, mol_p],
        timeout=MCS_TIMEOUT_SEC,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
    )
    if mcs is None or mcs.canceled or mcs.numAtoms <= 0:
        return None

    mcs_smarts = _norm(getattr(mcs, "smartsString", ""))
    if not mcs_smarts:
        return None

    mcs_query = Chem.MolFromSmarts(mcs_smarts)
    if mcs_query is None:
        return None

    match_s = mol_s.GetSubstructMatch(mcs_query)
    if not match_s:
        return None

    matched_set = set(match_s)
    all_atoms = set(range(mol_s.GetNumAtoms()))
    changed_atoms = sorted(list(all_atoms - matched_set))
    if not changed_atoms:
        return None

    true_site = int(changed_atoms[0])
    if true_site < 0 or true_site >= mol_s.GetNumAtoms():
        return None

    true_atom = mol_s.GetAtomWithIdx(true_site)

    candidate_sites: List[int] = []
    for idx in range(mol_s.GetNumAtoms()):
        atom = mol_s.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() == true_atom.GetAtomicNum() and atom.GetIsAromatic() == true_atom.GetIsAromatic():
            candidate_sites.append(int(idx))

    if len(candidate_sites) < 2:
        return None
    if true_site not in candidate_sites:
        return None

    return true_site, candidate_sites


def _select_output_dir() -> Path:
    try:
        c_free = shutil.disk_usage("C:/").free
    except Exception:
        return Path(".")

    if c_free < 8 * 1024 * 1024 * 1024:
        d_path = Path("D:/YangLu")
        try:
            d_free = shutil.disk_usage("D:/").free
            if d_free > 10 * 1024 * 1024 * 1024:
                d_path.mkdir(parents=True, exist_ok=True)
                return d_path
        except Exception:
            pass

    return Path(".")


def build_enzyme_lookup() -> Dict[str, Dict[str, str]]:
    enzyme_df = pd.read_csv(ENZYME_FILE, dtype=str, keep_default_na=False)
    _ensure_required_columns(enzyme_df, ["enzyme_registry_id", "sequence", "uniprot_primary"], "enzyme_registry")

    lookup_df = enzyme_df[["enzyme_registry_id", "sequence", "uniprot_primary"]].drop_duplicates(
        subset=["enzyme_registry_id"], keep="first"
    )

    enzyme_dict: Dict[str, Dict[str, str]] = {}
    for _, row in lookup_df.iterrows():
        eid = _norm(row["enzyme_registry_id"])
        if not eid:
            continue
        enzyme_dict[eid] = {
            "sequence": _norm(row["sequence"]),
            "uniprot_primary": _norm(row["uniprot_primary"]),
        }
    return enzyme_dict


def run_pipeline() -> None:
    RDLogger.DisableLog("rdApp.warning")

    out_dir = _select_output_dir()
    reaction_expanded_path = out_dir / REACTION_EXPANDED
    output_path = out_dir / OUTPUT_FILE

    print(f"output_dir: {str(out_dir)}")

    reaction_df = pd.read_csv(REACTION_FILE, dtype=str, keep_default_na=False)
    _ensure_required_columns(
        reaction_df,
        ["enzyme_registry_id", "substrate_smiles", "product_smiles", "reaction"],
        "reaction_linkage",
    )
    enzyme_dict = build_enzyme_lookup()

    reaction_columns = list(reaction_df.columns)

    original_rows = len(reaction_df)
    expanded_rows = 0

    total_input = 0
    valid_samples = 0
    filtered_out = 0
    sum_n_candidates = 0

    site_cache: Dict[Tuple[str, str], Optional[Tuple[int, List[int]]]] = {}

    with open(reaction_expanded_path, "w", newline="", encoding="utf-8") as f_exp, open(
        output_path, "w", newline="", encoding="utf-8"
    ) as f_site:
        exp_writer = csv.DictWriter(f_exp, fieldnames=reaction_columns)
        exp_writer.writeheader()

        site_columns = [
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
        ]
        site_writer = csv.DictWriter(f_site, fieldnames=site_columns)
        site_writer.writeheader()

        for i, row in reaction_df.iterrows():
            row_dict = {c: _norm(row.get(c, "")) for c in reaction_columns}
            enzyme_ids = _split_ids(row_dict.get("enzyme_registry_id", ""))

            for enzyme_registry_id in enzyme_ids:
                expanded_row = dict(row_dict)
                expanded_row["enzyme_registry_id"] = enzyme_registry_id

                assert ";" not in enzyme_registry_id, "expanded enzyme_registry_id still contains ';'"
                assert enzyme_registry_id != "", "expanded enzyme_registry_id is empty"

                exp_writer.writerow(expanded_row)
                expanded_rows += 1

                total_input += 1
                substrate_smiles = _norm(expanded_row.get("substrate_smiles", ""))
                product_smiles = _norm(expanded_row.get("product_smiles", ""))
                reaction = _norm(expanded_row.get("reaction", ""))

                if not substrate_smiles or not product_smiles:
                    filtered_out += 1
                    continue

                cache_key = (substrate_smiles, product_smiles)
                if cache_key not in site_cache:
                    site_cache[cache_key] = _find_true_site_and_candidates(substrate_smiles, product_smiles)
                site_info = site_cache[cache_key]
                if site_info is None:
                    filtered_out += 1
                    continue

                true_site, candidate_sites = site_info

                assert isinstance(candidate_sites, list), "candidate_sites must be list"
                assert len(candidate_sites) >= 2, "candidate_sites length must be >= 2"
                assert true_site in candidate_sites, "true_site must be in candidate_sites"

                enzyme_info = enzyme_dict.get(enzyme_registry_id, {"sequence": "", "uniprot_primary": ""})
                sequence = _norm(enzyme_info.get("sequence", ""))
                uniprot_primary = _norm(enzyme_info.get("uniprot_primary", ""))
                has_sequence = 1 if sequence else 0

                site_row = {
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

                # Step 9 consistency checks.
                assert ";" not in str(site_row["enzyme_registry_id"]), "output enzyme_registry_id contains ';'"
                assert isinstance(site_row["sequence"], str), "sequence must be string"
                assert site_row["has_sequence"] in [0, 1], "has_sequence must be binary"
                cand_parts = [x for x in str(site_row["candidate_sites"]).split(";") if x != ""]
                assert len(cand_parts) >= 2, "serialized candidate_sites length must be >= 2"
                assert str(site_row["true_site"]) in cand_parts, "true_site must be in candidate_sites"

                site_writer.writerow(site_row)
                valid_samples += 1
                sum_n_candidates += int(site_row["n_candidates"])

            processed = i + 1
            if processed % PROGRESS_EVERY == 0:
                print(f"processed reaction rows {processed}/{original_rows}, expanded {expanded_rows}, valid {valid_samples}")

    avg_enzymes = float(expanded_rows / original_rows) if original_rows else 0.0
    avg_n_candidates = float(sum_n_candidates / valid_samples) if valid_samples else 0.0

    print(f"原始行数: {original_rows}")
    print(f"expanded 后行数: {expanded_rows}")
    print(f"平均每条 reaction 的 enzyme 数: {avg_enzymes:.4f}")

    print(f"total_input: {total_input}")
    print(f"valid_samples: {valid_samples}")
    print(f"filtered_out: {filtered_out}")
    print(f"avg_n_candidates: {avg_n_candidates:.4f}")

    print(f"已保存: {reaction_expanded_path}")
    print(f"已保存: {output_path}")

    old_file = Path("site_selectivity_samples.csv")
    if old_file.exists():
        old_count = len(pd.read_csv(old_file, dtype=str, keep_default_na=False))
        print(f"old_valid_samples vs new_valid_samples: {old_count} vs {valid_samples}")
    else:
        print("old_valid_samples vs new_valid_samples: old file not available")


def main() -> None:
    run_pipeline()


if __name__ == "__main__":
    main()
