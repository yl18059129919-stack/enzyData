from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

import pandas as pd
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from tqdm import tqdm


DEFAULT_INPUT_ROOT = Path(r"E:\enzyml_data\enzycontrol\EnzyBind\EnzyBind")
DEFAULT_OUTPUT_CSV = Path(r"C:\Users\YangLu\Desktop\data scraping\enzycontrol_binding_dataset_2026-04-05.csv")
DEFAULT_OUTPUT_JSON = Path(r"C:\Users\YangLu\Desktop\data scraping\enzycontrol_binding_report_2026-04-05.json")

FIELD_ORDER = [
    "supervision_tier",
    "source_origin",
    "source_dataset",
    "source_role",
    "has_sequence",
    "ecnumber",
    "ec_level3",
    "ec_level4",
    "substrate_smiles",
    "product_smiles",
    "candidate_sites",
    "true_site",
    "n_candidates",
    "enzyme",
    "reaction",
    "uniprot_primary",
    "sequence_source",
    "structure_index",
    "reaction_id_raw",
    "quality_score",
    "quality_bucket",
    "quality_subtier",
    "entry_id",
    "uniprot_all",
    "enzyme_proxy",
    "link_key",
    "protein_link_status",
    "resolved_sequence",
    "resolved_sequence_source",
    "resolved_uniprot",
    "cross_source_completion_status",
]

COFACTOR_KEYWORDS = [
    "ATP",
    "ADP",
    "AMP",
    "NAD",
    "NADH",
    "NADP",
    "FAD",
    "FMN",
    "HEME",
    "COA",
    "SAM",
]

AA3_TO_1 = {k.upper(): v.upper() for k, v in protein_letters_3to1.items()}
AA3_TO_1.update(
    {
        "MSE": "M",
        "SEC": "C",
        "PYL": "K",
        "HID": "H",
        "HIE": "H",
        "HIP": "H",
    }
)


def _ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def _collect_enzybind_roots(input_root: Path) -> list[Path]:
    if input_root.exists() and input_root.is_dir() and "*" not in str(input_root):
        parent = input_root.parent
        siblings = sorted([p for p in parent.glob(f"{input_root.name}*") if p.is_dir()])
        return siblings if siblings else [input_root]

    parent = input_root.parent
    pattern = input_root.name
    return sorted([p for p in parent.glob(pattern) if p.is_dir()])


def _collect_structure_dirs(input_root: Path) -> list[Path]:
    roots = _collect_enzybind_roots(input_root)
    structure_dirs: list[Path] = []
    for root in roots:
        for child in sorted(root.iterdir()):
            if child.is_dir():
                structure_dirs.append(child)
    return structure_dirs


def _pick_ligand_file(structure_dir: Path) -> Path | None:
    sdf = sorted(structure_dir.glob("*_ligand.sdf"))
    if sdf:
        return sdf[0]
    mol2 = sorted(structure_dir.glob("*_ligand.mol2"))
    if mol2:
        return mol2[0]
    return None


def _pick_protein_file(structure_dir: Path) -> Path | None:
    processed = sorted(structure_dir.glob("*_protein_processed.pdb"))
    if processed:
        return processed[0]
    protein = sorted(structure_dir.glob("*_protein.pdb"))
    if protein:
        return protein[0]
    return None


def _pick_pocket_file(structure_dir: Path) -> Path | None:
    pockets = sorted(structure_dir.glob("*_pocket.pdb"))
    return pockets[0] if pockets else None


def _extract_ligand_name(mol: Chem.Mol, ligand_file: Path) -> str:
    if mol.HasProp("_Name"):
        name = mol.GetProp("_Name").strip()
        if name:
            return name
    for key in ("NAME", "COMPND", "LIGAND", "MOLENAME"):
        if mol.HasProp(key):
            value = mol.GetProp(key).strip()
            if value:
                return value
    return ligand_file.stem


def _load_ligand_mol(ligand_file: Path) -> Chem.Mol | None:
    suffix = ligand_file.suffix.lower()
    if suffix == ".sdf":
        supplier = Chem.SDMolSupplier(str(ligand_file), removeHs=False, sanitize=True)
        for mol in supplier:
            if mol is not None:
                return mol
        return None
    if suffix == ".mol2":
        return Chem.MolFromMol2File(str(ligand_file), sanitize=True, removeHs=False)
    return None


def _standardize_smiles(mol: Chem.Mol) -> str:#3D 分子 → 标准化 SMILES
    parent = rdMolStandardize.FragmentParent(mol)// 去掉碎片
    uncharger = rdMolStandardize.Uncharger()
    neutral = uncharger.uncharge(parent)// 去掉电荷
    smiles = Chem.MolToSmiles(neutral, canonical=True)// 生成标准 SMILES
    if not smiles:
        return ""
    if Chem.MolFromSmiles(smiles) is None:
        return ""
    return smiles


def _is_cofactor(smiles: str, ligand_name: str) -> bool://判断是不是辅酶，是的话，删
    s = smiles.upper()
    n = ligand_name.upper()
    for kw in COFACTOR_KEYWORDS:
        if kw in s or kw in n:
            return True
    return False


def _extract_sequence_from_pdb(protein_pdb: Path) -> str://从PDB提取氨基酸 → 拼成序列，用的是 Biopython + PDBParser，官方标准工具
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(protein_pdb.stem, str(protein_pdb))

    sequence_chars: list[str] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                # Keep only standard residues from polymer chains.
                if residue.id[0] != " ":
                    continue
                aa3 = residue.get_resname().strip().upper()
                aa1 = AA3_TO_1.get(aa3, "")
                if aa1:
                    sequence_chars.append(aa1)
        break

    sequence = "".join(sequence_chars).upper()
    sequence = re.sub(r"[^A-Z]", "", sequence)
    return sequence


def _extract_candidate_sites(pocket_pdb: Path | None) -> list[int]:
    if pocket_pdb is None or not pocket_pdb.exists():
        return []

    residues: set[int] = set()
    with pocket_pdb.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            raw_resid = line[22:26].strip()
            if not raw_resid:
                continue
            try:
                residues.add(int(raw_resid))
            except ValueError:
                continue
    return sorted(residues)


def _build_row(structure_id: str, sequence: str, substrate_smiles: str, candidate_sites: list[int]) -> dict[str, Any]:
    n_candidates = len(candidate_sites)
    return {
        "supervision_tier": "binding",
        "source_origin": "enzycontrol",
        "source_dataset": "enzybind",
        "source_role": "binding",
        "has_sequence": "TRUE",
        "ecnumber": "",
        "ec_level3": "",
        "ec_level4": "",
        "substrate_smiles": substrate_smiles,
        "product_smiles": "",
        "candidate_sites": candidate_sites,
        "true_site": -1,
        "n_candidates": n_candidates,
        "enzyme": sequence,
        "reaction": f"BINDING: {structure_id}",
        "uniprot_primary": "",
        "sequence_source": "pdb_extracted",
        "structure_index": structure_id,
        "reaction_id_raw": f"binding_{structure_id}",
        "quality_score": 3.5,
        "quality_bucket": "binding_quality",
        "quality_subtier": "structure_backed",
        "entry_id": -1,
        "uniprot_all": "",
        "enzyme_proxy": "",
        "link_key": structure_id,
        "protein_link_status": "structure_only",
        "resolved_sequence": sequence,
        "resolved_sequence_source": "pdb_extracted",
        "resolved_uniprot": "",
        "cross_source_completion_status": "structure_only",
    }


def build_enzycontrol_binding_dataset(input_root: Path, output_csv: Path, output_json: Path) -> None:
    structure_dirs = _collect_structure_dirs(input_root)

    total_structures = len(structure_dirs)
    filtered_missing_files = 0
    filtered_invalid_smiles = 0
    filtered_cofactor = 0
    filtered_invalid_sequence = 0

    rows: list[dict[str, Any]] = []

    for structure_dir in tqdm(structure_dirs, desc="Processing EnzyBind"):
        structure_id = structure_dir.name

        ligand_file = _pick_ligand_file(structure_dir)
        protein_file = _pick_protein_file(structure_dir)
        pocket_file = _pick_pocket_file(structure_dir)

        if ligand_file is None or protein_file is None:
            filtered_missing_files += 1
            continue

        mol = _load_ligand_mol(ligand_file)
        if mol is None:
            filtered_invalid_smiles += 1
            continue

        try:
            substrate_smiles = _standardize_smiles(mol)
        except Exception:
            filtered_invalid_smiles += 1
            continue

        if not substrate_smiles:
            filtered_invalid_smiles += 1
            continue

        ligand_name = _extract_ligand_name(mol, ligand_file)
        if _is_cofactor(substrate_smiles, ligand_name):
            filtered_cofactor += 1
            continue

        try:
            sequence = _extract_sequence_from_pdb(protein_file)
        except Exception:
            filtered_invalid_sequence += 1
            continue

        if not sequence or len(sequence) < 50:
            filtered_invalid_sequence += 1
            continue

        candidate_sites = _extract_candidate_sites(pocket_file)
        row = _build_row(structure_id, sequence, substrate_smiles, candidate_sites)
        rows.append(row)

    pre_dedup_count = len(rows)
    dedup_map: dict[tuple[str, str], dict[str, Any]] = {}
    for row in rows:
        key = (row["enzyme"], row["substrate_smiles"])
        if key not in dedup_map:
            dedup_map[key] = row

    dedup_rows = list(dedup_map.values())
    deduplicated = pre_dedup_count - len(dedup_rows)

    for idx, row in enumerate(dedup_rows, start=1):
        row["entry_id"] = idx

    output_df = pd.DataFrame(dedup_rows)
    if output_df.empty:
        output_df = pd.DataFrame(columns=FIELD_ORDER)
    else:
        output_df = output_df[FIELD_ORDER]

    # Keep list-like candidate_sites serialized in CSV and enforce empty product_smiles.
    output_df["candidate_sites"] = output_df["candidate_sites"].apply(lambda x: json.dumps(x, ensure_ascii=False))
    output_df["product_smiles"] = ""

    _ensure_parent(output_csv)
    _ensure_parent(output_json)

    output_df.to_csv(output_csv, index=False, encoding="utf-8")

    report = {
        "total_structures": total_structures,
        "valid_samples": len(dedup_rows),
        "filtered_missing_files": filtered_missing_files,
        "filtered_invalid_smiles": filtered_invalid_smiles,
        "filtered_cofactor": filtered_cofactor,
        "filtered_invalid_sequence": filtered_invalid_sequence,
        "deduplicated": deduplicated,
    }

    with output_json.open("w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build strict EnzyControl(EnzyBind) enzyme-substrate binding dataset with candidate sites."
    )
    parser.add_argument("--input-root", type=Path, default=DEFAULT_INPUT_ROOT)
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV)
    parser.add_argument("--output-json", type=Path, default=DEFAULT_OUTPUT_JSON)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_enzycontrol_binding_dataset(
        input_root=args.input_root,
        output_csv=args.output_csv,
        output_json=args.output_json,
    )


if __name__ == "__main__":
    main()
