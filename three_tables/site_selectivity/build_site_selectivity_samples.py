#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from typing import Any, Dict, List, Optional, Tuple

import pandas as pd
from rdkit import RDLogger
from rdkit import Chem
from rdkit.Chem import rdFMCS


# =========================
# Editable Configuration
# =========================
REACTION_FILE = "reaction_linkage_enriched.csv"
ENZYME_FILE = "enzyme_registry_enriched.csv"
OUTPUT_FILE = "site_selectivity_samples.csv"

MAX_ROWS = None
PROGRESS_EVERY = 5000
MCS_TIMEOUT_SEC = 2


# =========================
# Helpers
# =========================
def _info(msg: str) -> None:
    print(f"[info] {msg}")


def _warn(msg: str) -> None:
    print(f"[warning] {msg}")


def _norm(v: Any) -> str:
    if v is None:
        return ""
    s = str(v).strip()
    if s.lower() in {"nan", "none", "null"}:
        return ""
    return s


def _ensure_required_columns(df: pd.DataFrame, required: List[str], name: str) -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise RuntimeError(f"{name} missing required columns: {missing}")


def _atom_signature(atom: Chem.Atom) -> Tuple[int, bool, int, int]:
    return (
        int(atom.GetAtomicNum()),
        bool(atom.GetIsAromatic()),
        int(atom.GetFormalCharge()),
        int(atom.GetDegree()),
    )


def _find_true_site_and_candidates(substrate_smiles: str, product_smiles: str) -> Optional[Tuple[int, List[int]]]:
    mol_s = Chem.MolFromSmiles(substrate_smiles)
    mol_p = Chem.MolFromSmiles(product_smiles)
    if mol_s is None or mol_p is None:
        return None

    # MCS is used as shared scaffold between substrate and product.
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

    # Reaction center proxy: atoms in substrate outside MCS match.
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
        if (
            atom.GetAtomicNum() == true_atom.GetAtomicNum()
            and atom.GetIsAromatic() == true_atom.GetIsAromatic()
        ):
            candidate_sites.append(int(idx))

    # Must satisfy supervision constraints.
    if len(candidate_sites) < 2:
        return None
    if true_site not in candidate_sites:
        return None

    return true_site, candidate_sites


def _find_true_site_and_candidates_with_reason(
    substrate_smiles: str, product_smiles: str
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


def build_samples() -> pd.DataFrame:
    RDLogger.DisableLog("rdApp.warning")

    reaction_df = pd.read_csv(REACTION_FILE, dtype=str, keep_default_na=False)
    enzyme_df = pd.read_csv(ENZYME_FILE, dtype=str, keep_default_na=False)

    _ensure_required_columns(
        reaction_df,
        ["enzyme_registry_id", "substrate_smiles", "product_smiles", "reaction"],
        "reaction_linkage",
    )
    _ensure_required_columns(enzyme_df, ["enzyme_registry_id", "sequence", "uniprot_primary"], "enzyme_registry")

    if MAX_ROWS is not None:
        reaction_df = reaction_df.head(int(MAX_ROWS)).copy()

    enzyme_info = (
        enzyme_df[["enzyme_registry_id", "sequence", "uniprot_primary"]]
        .drop_duplicates(subset=["enzyme_registry_id"], keep="first")
        .copy()
    )
    enzyme_map: Dict[str, Tuple[str, str]] = {}
    for _, r in enzyme_info.iterrows():
        enzyme_map[_norm(r["enzyme_registry_id"])] = (_norm(r["sequence"]), _norm(r["uniprot_primary"]))

    total_input = len(reaction_df)
    kept = 0
    filtered_out = 0

    fail_smiles_parse = 0
    fail_mcs = 0
    fail_no_change = 0
    fail_candidate_lt2 = 0
    fail_true_not_in_candidate = 0
    success = 0

    rows: List[Dict[str, Any]] = []
    site_cache: Dict[Tuple[str, str], Tuple[Optional[Tuple[int, List[int]]], str]] = {}

    for i, row in reaction_df.iterrows():
        processed = i + 1
        if processed % PROGRESS_EVERY == 0:
            print(f"processed {processed} rows, kept {kept} samples")

        try:
            enzyme_registry_id = _norm(row.get("enzyme_registry_id", ""))
            substrate_smiles = _norm(row.get("substrate_smiles", ""))
            product_smiles = _norm(row.get("product_smiles", ""))
            reaction = _norm(row.get("reaction", ""))

            if not substrate_smiles or not product_smiles:
                fail_smiles_parse += 1
                filtered_out += 1
                continue

            cache_key = (substrate_smiles, product_smiles)
            if cache_key not in site_cache:
                site_cache[cache_key] = _find_true_site_and_candidates_with_reason(substrate_smiles, product_smiles)
            site_info, reason = site_cache[cache_key]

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

            if site_info is None:
                filtered_out += 1
                continue

            true_site, candidate_sites = site_info
            if len(candidate_sites) < 2 or true_site not in candidate_sites:
                filtered_out += 1
                continue

            sequence, uniprot_primary = enzyme_map.get(enzyme_registry_id, ("", ""))
            has_sequence = 1 if _norm(sequence) else 0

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
            kept += 1
            success += 1

        except Exception:
            fail_mcs += 1
            filtered_out += 1
            continue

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
    print(f"avg_n_candidates: {round(avg_n_candidates, 4)}")

    print("=== FILTER BREAKDOWN ===")
    print(f"fail_smiles_parse: {fail_smiles_parse}")
    print(f"fail_mcs: {fail_mcs}")
    print(f"fail_no_change: {fail_no_change}")
    print(f"fail_candidate_lt2: {fail_candidate_lt2}")
    print(f"fail_true_not_in_candidate: {fail_true_not_in_candidate}")
    print(f"success: {success}")
    print("after_optimization_expected_gain:")
    print(f"candidate_relaxed: {fail_candidate_lt2}")
    print(f"mcs_improvable: {fail_mcs}")

    return out_df


def main() -> None:
    _info("Start build_site_selectivity_samples")
    df = build_samples()
    df.to_csv(OUTPUT_FILE, index=False)
    _info(f"Output saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
