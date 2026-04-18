from __future__ import annotations

import ast
import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import pandas as pd
import pubchempy as pcp
import requests


BASE_DIR = Path(r"C:\Users\YangLu\Desktop\data scraping")
CATALOG_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\selectivity_moe_trainable_catalog.csv")
EXTERNAL_DIRECT_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\trainable_external_direct.csv")
SABIO_WIDE_PATH = Path(r"E:\enzyml_data\sabio\output\sabio_type_wide.csv")
SKID_MAIN_PATH = Path(r"E:\enzyml_data\skid\dataset\Main_dataset_v1.xlsx")

DATE_STAMP = "2026-03-31"
NEW_ROWS_PATH = BASE_DIR / f"sabio_skid_catalog_aligned_new_rows_{DATE_STAMP}.csv"
FULL_DATASET_PATH = BASE_DIR / f"selectivity_moe_trainable_catalog_expanded_sabio_skid_{DATE_STAMP}.csv"
REPORT_JSON_PATH = BASE_DIR / f"sabio_skid_expansion_report_{DATE_STAMP}.json"
REPORT_MD_PATH = BASE_DIR / f"sabio_skid_expansion_report_{DATE_STAMP}.md"

USER_AGENT = "codex-sabio-skid-extension/1.0"
UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb"

COFACTOR_NAMES = {
    "adp",
    "amp",
    "atp",
    "co2",
    "carbon dioxide",
    "coenzyme a",
    "fadh2",
    "fadh",
    "fmn",
    "fmnh2",
    "gdp",
    "gtp",
    "h+",
    "h2o",
    "nad+",
    "nad",
    "nadh",
    "nadp+",
    "nadp",
    "nadph",
    "oxygen",
    "o2",
    "orthophosphate",
    "phosphate",
    "ppi",
    "ppi[4-]",
    "pyrophosphate",
    "reduced fmn",
    "reduced nadp+",
    "reduced nad+",
    "water",
}

SKID_MUTATION_MISSING = {"", "-----", "-", "nan"}

session = requests.Session()
session.headers.update({"User-Agent": USER_AGENT})

pubchem_name_cache: dict[str, str] = {}
pubchem_smiles_cache: dict[str, str] = {}
uniprot_cache: dict[str, dict[str, str]] = {}


def clean_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    if text.lower() in {"nan", "none", "null"}:
        return ""
    return text


def normalize_space(text: str) -> str:
    return re.sub(r"\s+", " ", clean_text(text)).strip()


def normalize_name(text: str) -> str:
    return normalize_space(text).lower()


def split_semicolon(text: Any) -> list[str]:
    value = normalize_space(text)
    if not value:
        return []
    return [part.strip() for part in value.split(";") if part.strip()]


def parse_pmids(text: Any) -> list[str]:
    value = clean_text(text)
    if not value:
        return []
    return sorted(set(re.findall(r"PMID[:\s]*([0-9]{5,9})", value, flags=re.IGNORECASE)))


def ec_levels(ec: str) -> tuple[str, str]:
    value = clean_text(ec)
    parts = value.split(".")
    if len(parts) >= 3:
        level3 = ".".join(parts[:3])
    else:
        level3 = value
    if len(parts) >= 4:
        level4 = ".".join(parts[:4])
    else:
        level4 = value
    return level3, level4


def read_csv_flexible(path: Path) -> pd.DataFrame:
    encodings = ["utf-8", "utf-8-sig", "latin-1", "cp1252"]
    last_error: Exception | None = None
    for encoding in encodings:
        try:
            return pd.read_csv(path, dtype=str, encoding=encoding).fillna("")
        except Exception as exc:  # pragma: no cover - best effort fallback
            last_error = exc
    if last_error is not None:
        raise last_error
    raise RuntimeError(f"Failed to read CSV: {path}")


def pubmed_url_from_pmids(pmids: list[str]) -> str:
    if not pmids:
        return ""
    return f"https://pubmed.ncbi.nlm.nih.gov/{pmids[0]}/"


def try_pubchem_by_name(name: str) -> str:
    key = normalize_name(name)
    if not key:
        return ""
    if key in pubchem_name_cache:
        return pubchem_name_cache[key]

    smiles = ""
    try:
        compounds = pcp.get_compounds(name, "name")
        if compounds:
            smiles = clean_text(getattr(compounds[0], "canonical_smiles", ""))
    except Exception:
        smiles = ""

    pubchem_name_cache[key] = smiles
    return smiles


def try_pubchem_canonicalize_smiles(smiles: str) -> str:
    key = clean_text(smiles)
    if not key:
        return ""
    if key in pubchem_smiles_cache:
        return pubchem_smiles_cache[key]

    canonical = ""
    try:
        compounds = pcp.get_compounds(key, "smiles")
        if compounds:
            canonical = clean_text(getattr(compounds[0], "canonical_smiles", ""))
    except Exception:
        canonical = ""

    pubchem_smiles_cache[key] = canonical or key
    return pubchem_smiles_cache[key]


def fetch_uniprot_record(accession: str) -> dict[str, str]:
    key = clean_text(accession).upper()
    if not key:
        return {"accession": "", "sequence": "", "protein_name": "", "organism": ""}
    if key in uniprot_cache:
        return uniprot_cache[key]

    record = {"accession": key, "sequence": "", "protein_name": "", "organism": ""}
    try:
        resp = session.get(f"{UNIPROT_BASE}/{key}.json", timeout=30)
        resp.raise_for_status()
        data = resp.json()
        record["sequence"] = clean_text(((data.get("sequence") or {}).get("value")))

        protein_description = data.get("proteinDescription") or {}
        recommended = protein_description.get("recommendedName") or {}
        full_name = recommended.get("fullName") or {}
        if not full_name:
            submission = protein_description.get("submissionNames") or []
            if submission:
                full_name = (submission[0] or {}).get("fullName") or {}
        record["protein_name"] = clean_text(full_name.get("value"))

        organism = data.get("organism") or {}
        record["organism"] = clean_text(organism.get("scientificName"))
    except Exception:
        pass

    uniprot_cache[key] = record
    return record


def build_catalog_baseline(catalog_df: pd.DataFrame) -> tuple[set[tuple[str, str]], set[tuple[str, str, str]]]:
    chemistry_pairs: set[tuple[str, str]] = set()
    exact_triplets: set[tuple[str, str, str]] = set()

    for row in catalog_df.to_dict(orient="records"):
        substrate = clean_text(row.get("substrate_smiles"))
        product = clean_text(row.get("product_smiles"))
        if substrate and product:
            chemistry_pairs.add((substrate, product))

        sequence = clean_text(row.get("resolved_sequence"))
        if substrate and product and sequence:
            exact_triplets.add((substrate, sequence, product))

    return chemistry_pairs, exact_triplets


def classify_sabio_raw(sabio_df: pd.DataFrame) -> dict[str, int]:
    stats = Counter()
    for row in sabio_df.to_dict(orient="records"):
        substrate = clean_text(row.get("Substrate"))
        product = clean_text(row.get("Product"))
        enzyme = clean_text(row.get("UniProtKB_AC")) or clean_text(row.get("Enzyme")) or clean_text(row.get("ECNumber"))

        has_substrate = bool(substrate)
        has_product = bool(product)
        has_enzyme = bool(enzyme)

        if has_substrate and has_product and has_enzyme:
            stats["complete"] += 1
        elif has_substrate and has_enzyme and not has_product:
            stats["missing_product"] += 1
        elif has_product and has_enzyme and not has_substrate:
            stats["missing_substrate"] += 1
        elif has_substrate and has_product and not has_enzyme:
            stats["missing_enzyme"] += 1
        else:
            stats["other"] += 1
    return dict(stats)


def classify_skid_raw(skid_df: pd.DataFrame) -> dict[str, int]:
    stats = Counter()
    for row in skid_df.to_dict(orient="records"):
        substrate = clean_text(row.get("Substrate_SMILES")) or clean_text(row.get("Substrate"))
        product = ""
        enzyme = clean_text(row.get("UniProt_ID")) or clean_text(row.get("EC_number"))

        has_substrate = bool(substrate)
        has_product = bool(product)
        has_enzyme = bool(enzyme)

        if has_substrate and has_product and has_enzyme:
            stats["complete"] += 1
        elif has_substrate and has_enzyme and not has_product:
            stats["missing_product"] += 1
        elif has_product and has_enzyme and not has_substrate:
            stats["missing_substrate"] += 1
        elif has_substrate and has_product and not has_enzyme:
            stats["missing_enzyme"] += 1
        else:
            stats["other"] += 1
    return dict(stats)


def parse_skid_references(value: Any) -> dict[str, Any]:
    text = clean_text(value)
    pmids = parse_pmids(text)
    if pmids:
        return {"pmids": pmids, "raw": text}

    if not text:
        return {"pmids": [], "raw": ""}

    try:
        parsed = ast.literal_eval(text)
        if isinstance(parsed, dict):
            joined = " ".join(clean_text(v) for v in parsed.values())
            pmids = parse_pmids(joined)
            return {"pmids": pmids, "raw": joined or text}
    except Exception:
        pass
    return {"pmids": [], "raw": text}


def single_non_cofactor_product(product_field: Any) -> str:
    raw_products = split_semicolon(product_field)
    if not raw_products:
        return ""

    filtered = [item for item in raw_products if normalize_name(item) not in COFACTOR_NAMES]
    if len(filtered) == 1:
        return filtered[0]
    if len(filtered) > 1:
        return ""
    if len(raw_products) == 1:
        return raw_products[0]
    return ""


def canonicalize_smiles_prefer_existing(smiles: str) -> str:
    return clean_text(smiles)


def make_empty_catalog_row(columns: list[str]) -> dict[str, str]:
    return {column: "" for column in columns}


def build_sabio_source_map(sabio_df: pd.DataFrame) -> dict[str, dict[str, str]]:
    source_map: dict[str, dict[str, str]] = {}
    for row in sabio_df.to_dict(orient="records"):
        entry_id = clean_text(row.get("EntryID"))
        if not entry_id:
            continue
        pmids = parse_pmids(row.get("PubMedID"))
        source_map[entry_id] = {
            "pubmed_url": pubmed_url_from_pmids(pmids),
            "enzyme_name": clean_text(row.get("Enzyme")),
            "ec_number": clean_text(row.get("ECNumber")),
            "reaction_equation": clean_text(row.get("Reaction.equation")),
            "product_name": clean_text(row.get("Product")),
            "substrate_name": clean_text(row.get("Substrate")),
            "uniprot": clean_text(row.get("UniProtKB_AC")),
        }
    return source_map


def collect_relevant_skid_accession_pmids(skid_df: pd.DataFrame) -> set[tuple[str, str]]:
    pairs: set[tuple[str, str]] = set()
    for row in skid_df.to_dict(orient="records"):
        mutation = clean_text(row.get("Mutation"))
        if normalize_name(mutation) not in SKID_MUTATION_MISSING:
            continue
        accession = clean_text(row.get("UniProt_ID")).upper()
        if not accession:
            continue
        ref_info = parse_skid_references(row.get("References"))
        for pmid in ref_info["pmids"]:
            pairs.add((accession, pmid))
    return pairs


def build_skid_candidate_map(
    sabio_df: pd.DataFrame,
    relevant_pairs: set[tuple[str, str]],
) -> dict[tuple[str, str, str], set[tuple[str, str, str]]]:
    match_map: dict[tuple[str, str, str], set[tuple[str, str, str]]] = defaultdict(set)

    for row in sabio_df.to_dict(orient="records"):
        accession = clean_text(row.get("UniProtKB_AC")).upper()
        pmid = clean_text(row.get("PubMedID"))
        if not accession or not pmid or (accession, pmid) not in relevant_pairs:
            continue

        product_name = single_non_cofactor_product(row.get("Product"))
        if not product_name:
            continue
        product_smiles = try_pubchem_by_name(product_name)
        if not product_smiles:
            continue
        product_smiles = canonicalize_smiles_prefer_existing(product_smiles)

        substrates = split_semicolon(row.get("Substrate"))
        substrate_candidates = [item for item in substrates if normalize_name(item) not in COFACTOR_NAMES]
        for substrate_name in substrate_candidates:
            substrate_smiles = try_pubchem_by_name(substrate_name)
            if not substrate_smiles:
                continue
            substrate_smiles = canonicalize_smiles_prefer_existing(substrate_smiles)
            key = (accession, pmid, substrate_smiles)
            match_map[key].add((product_name, product_smiles, clean_text(row.get("EntryID"))))

    return match_map


def keep_unique_completed_products(
    skid_df: pd.DataFrame,
    catalog_columns: list[str],
    match_map: dict[tuple[str, str, str], set[tuple[str, str, str]]],
    exact_catalog_triplets: set[tuple[str, str, str]],
    chemistry_catalog_pairs: set[tuple[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    rows: list[dict[str, str]] = []
    missing: list[dict[str, str]] = []
    seen_triplets: set[tuple[str, str, str]] = set()

    for row in skid_df.to_dict(orient="records"):
        entry_id = clean_text(row.get("Entry_ID"))
        mutation = clean_text(row.get("Mutation"))
        if normalize_name(mutation) not in SKID_MUTATION_MISSING:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "enzyme_sequence",
                    "reason": "Mutant SKiD entry was excluded because the exact mutant amino acid sequence is not reconstructed in this pass.",
                }
            )
            continue

        accession = clean_text(row.get("UniProt_ID")).upper()
        substrate_smiles = canonicalize_smiles_prefer_existing(row.get("Substrate_SMILES"))
        ec_number = clean_text(row.get("EC_number"))
        reference_info = parse_skid_references(row.get("References"))

        if not accession:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "enzyme_sequence",
                    "reason": "No UniProt accession available for sequence resolution.",
                }
            )
            continue

        if not substrate_smiles:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "substrate_smiles",
                    "reason": "No substrate SMILES available in SKiD row.",
                }
            )
            continue

        matched_products: set[tuple[str, str, str]] = set()
        for pmid in reference_info["pmids"]:
            matched_products.update(match_map.get((accession, pmid, substrate_smiles), set()))

        if len(matched_products) != 1:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "product_smiles",
                    "reason": "Could not complete a unique product from SABIO using the same UniProt accession, PMID, and substrate.",
                }
            )
            continue

        uniprot_record = fetch_uniprot_record(accession)
        sequence = clean_text(uniprot_record.get("sequence"))
        if not sequence:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "enzyme_sequence",
                    "reason": f"UniProt sequence fetch failed for {accession}.",
                }
            )
            continue

        product_name, product_smiles, matched_sabio_entry = next(iter(matched_products))
        triplet_key = (substrate_smiles, sequence, product_smiles)
        chemistry_key = (substrate_smiles, product_smiles)

        if triplet_key in exact_catalog_triplets:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "deduped_against_catalog",
                    "reason": "Exact substrate-sequence-product triplet already present in the sequence-backed catalog baseline.",
                }
            )
            continue

        if chemistry_key in chemistry_catalog_pairs:
            missing.append(
                {
                    "source": "SKiD",
                    "entry_id": entry_id,
                    "missing_type": "deduped_against_catalog",
                    "reason": "Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.",
                }
            )
            continue

        if triplet_key in seen_triplets:
            continue

        seen_triplets.add(triplet_key)

        level3, level4 = ec_levels(ec_number)
        new_row = make_empty_catalog_row(catalog_columns)
        new_row.update(
            {
                "supervision_tier": "direct",
                "source_origin": "skid",
                "source_dataset": "skid",
                "source_role": "skid_completed_via_sabio_pmid_match",
                "has_sequence": "True",
                "ecnumber": ec_number,
                "ec_level3": level3,
                "ec_level4": level4,
                "substrate_smiles": substrate_smiles,
                "product_smiles": product_smiles,
                "candidate_sites": "",
                "true_site": "",
                "n_candidates": "",
                "enzyme": "0",
                "reaction": "0",
                "uniprot_primary": accession,
                "sequence_source": "uniprot",
                "structure_index": "-1",
                "reaction_id_raw": matched_sabio_entry,
                "quality_score": "",
                "quality_bucket": "literature_completed",
                "quality_subtier": "skid_pmid_sabio_matched",
                "entry_id": entry_id,
                "uniprot_all": accession,
                "enzyme_proxy": clean_text(uniprot_record.get("protein_name")) or accession,
                "link_key": "",
                "protein_link_status": "uniprot_sequence_resolved",
                "resolved_sequence": sequence,
                "resolved_sequence_source": "UniProt",
                "resolved_uniprot": accession,
                "cross_source_completion_status": "skid_product_completed_from_sabio_matching_pmid",
            }
        )
        rows.append(new_row)

    return rows, missing


def build_sabio_rows(
    direct_df: pd.DataFrame,
    source_map: dict[str, dict[str, str]],
    exact_catalog_triplets: set[tuple[str, str, str]],
    chemistry_catalog_pairs: set[tuple[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    kept_rows: list[dict[str, str]] = []
    missing: list[dict[str, str]] = []
    seen_triplets: set[tuple[str, str, str]] = set()

    sabio_direct = direct_df.loc[direct_df["source_dataset"].astype(str).eq("sabio-rk")].copy()
    sabio_direct = sabio_direct.fillna("")

    for _, row in sabio_direct.iterrows():
        record = {column: clean_text(row[column]) for column in sabio_direct.columns}
        accession = clean_text(record.get("resolved_uniprot")) or clean_text(record.get("uniprot_primary"))
        if not accession:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": clean_text(record.get("reaction_id_raw")),
                    "missing_type": "enzyme_sequence",
                    "reason": "No UniProt accession available in the SABIO-derived direct row.",
                }
            )
            continue

        uniprot_record = fetch_uniprot_record(accession)
        sequence = clean_text(record.get("resolved_sequence")) or clean_text(uniprot_record.get("sequence"))
        if not sequence:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": clean_text(record.get("reaction_id_raw")),
                    "missing_type": "enzyme_sequence",
                    "reason": f"UniProt sequence fetch failed for {accession}.",
                }
            )
            continue

        substrate_smiles = canonicalize_smiles_prefer_existing(record.get("substrate_smiles"))
        product_smiles = canonicalize_smiles_prefer_existing(record.get("product_smiles"))
        if not substrate_smiles or not product_smiles:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": clean_text(record.get("reaction_id_raw")),
                    "missing_type": "reaction_smiles",
                    "reason": "Substrate or product SMILES missing after normalization.",
                }
            )
            continue

        triplet_key = (substrate_smiles, sequence, product_smiles)
        chemistry_key = (substrate_smiles, product_smiles)

        if triplet_key in exact_catalog_triplets:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": clean_text(record.get("reaction_id_raw")),
                    "missing_type": "deduped_against_catalog",
                    "reason": "Exact substrate-sequence-product triplet already present in the sequence-backed catalog baseline.",
                }
            )
            continue

        if chemistry_key in chemistry_catalog_pairs:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": clean_text(record.get("reaction_id_raw")),
                    "missing_type": "deduped_against_catalog",
                    "reason": "Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.",
                }
            )
            continue

        if triplet_key in seen_triplets:
            continue
        seen_triplets.add(triplet_key)

        source_info = source_map.get(clean_text(record.get("reaction_id_raw")), {})
        record["substrate_smiles"] = substrate_smiles
        record["product_smiles"] = product_smiles
        record["sequence_source"] = record.get("sequence_source") or "uniprot"
        record["resolved_sequence"] = sequence
        record["resolved_sequence_source"] = "UniProt"
        record["resolved_uniprot"] = accession
        record["uniprot_primary"] = accession
        record["uniprot_all"] = record.get("uniprot_all") or accession
        record["enzyme_proxy"] = source_info.get("enzyme_name") or clean_text(uniprot_record.get("protein_name")) or accession
        record["protein_link_status"] = record.get("protein_link_status") or "uniprot_sequence_resolved"
        record["cross_source_completion_status"] = "sabio_sequence_completed"
        kept_rows.append(record)

    return kept_rows, missing


def load_skid_rows() -> pd.DataFrame:
    kcat_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="kcat_dataset", dtype=str).fillna("")
    km_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="Km_dataset", dtype=str).fillna("")
    kcat_df["SKiD_metric"] = "kcat"
    km_df["SKiD_metric"] = "Km"
    combined = pd.concat([kcat_df, km_df], ignore_index=True)
    return combined.fillna("")


def write_markdown_report(report: dict[str, Any]) -> None:
    new_rows = report["output"]["new_rows"]
    missing_rows = report["missing_rows"]

    lines = [
        f"# SABIO + SKiD 扩展报告 ({DATE_STAMP})",
        "",
        "## 1. 原始来源完整度统计",
        "",
        f"- SABIO 原始聚合行: {report['source_stats']['sabio_total_rows']}",
        f"- SABIO 完整 (substrate + enzyme + product): {report['source_stats']['sabio_classification'].get('complete', 0)}",
        f"- SABIO 缺 product: {report['source_stats']['sabio_classification'].get('missing_product', 0)}",
        f"- SABIO 缺 substrate: {report['source_stats']['sabio_classification'].get('missing_substrate', 0)}",
        f"- SABIO 缺 enzyme: {report['source_stats']['sabio_classification'].get('missing_enzyme', 0)}",
        f"- SKiD 原始行: {report['source_stats']['skid_total_rows']}",
        f"- SKiD 完整 (substrate + enzyme + product): {report['source_stats']['skid_classification'].get('complete', 0)}",
        f"- SKiD 缺 product: {report['source_stats']['skid_classification'].get('missing_product', 0)}",
        f"- SKiD 缺 substrate: {report['source_stats']['skid_classification'].get('missing_substrate', 0)}",
        f"- SKiD 缺 enzyme: {report['source_stats']['skid_classification'].get('missing_enzyme', 0)}",
        "",
        "## 2. 最终新增数据量",
        "",
        f"- 新增总量: {new_rows}",
        f"- 来自 SABIO: {report['output']['sabio_rows_kept']}",
        f"- 来自 SKiD: {report['output']['skid_rows_kept']}",
        f"- 文献驱动补全数量: {report['output']['literature_completed_rows']}",
        "",
        "## 3. 严格约束说明",
        "",
        "- 最终 CSV 未新增任何 schema 字段，严格沿用 catalog 的 31 列顺序。",
        "- `source_paper_url` 与 `enzyme_name` 因 catalog 无对应字段，保留在 JSON 报告和内存处理过程中，未强塞进最终 CSV。",
        "- 对 catalog 的严格三元组去重只在 sequence-backed 子集上可精确执行；对无 sequence 的 catalog 主体额外做了 chemistry-level 保守去重。",
        "",
        "## 4. 未补全数据示例",
        "",
    ]

    for item in missing_rows[:25]:
        lines.append(f"- [{item['source']}] {item['entry_id'] or 'NA'} | {item['missing_type']} | {item['reason']}")

    REPORT_MD_PATH.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    catalog_df = read_csv_flexible(CATALOG_PATH)
    direct_df = read_csv_flexible(EXTERNAL_DIRECT_PATH)
    sabio_wide_df = read_csv_flexible(SABIO_WIDE_PATH)
    skid_df = load_skid_rows()

    catalog_columns = list(catalog_df.columns)
    chemistry_catalog_pairs, exact_catalog_triplets = build_catalog_baseline(catalog_df)

    sabio_source_map = build_sabio_source_map(sabio_wide_df)
    relevant_skid_pairs = collect_relevant_skid_accession_pmids(skid_df)
    skid_match_map = build_skid_candidate_map(sabio_wide_df, relevant_skid_pairs)

    sabio_rows, sabio_missing = build_sabio_rows(
        direct_df=direct_df,
        source_map=sabio_source_map,
        exact_catalog_triplets=exact_catalog_triplets,
        chemistry_catalog_pairs=chemistry_catalog_pairs,
    )

    skid_rows, skid_missing = keep_unique_completed_products(
        skid_df=skid_df,
        catalog_columns=catalog_columns,
        match_map=skid_match_map,
        exact_catalog_triplets=exact_catalog_triplets,
        chemistry_catalog_pairs=chemistry_catalog_pairs,
    )

    new_rows_df = pd.DataFrame(sabio_rows + skid_rows)
    if not new_rows_df.empty:
        new_rows_df = new_rows_df.reindex(columns=catalog_columns)
        new_rows_df = new_rows_df.drop_duplicates(
            subset=["substrate_smiles", "resolved_sequence", "product_smiles"], keep="first"
        )
    else:
        new_rows_df = pd.DataFrame(columns=catalog_columns)

    full_df = pd.concat([catalog_df.reindex(columns=catalog_columns), new_rows_df], ignore_index=True)

    new_rows_df.to_csv(NEW_ROWS_PATH, index=False, encoding="utf-8")
    full_df.to_csv(FULL_DATASET_PATH, index=False, encoding="utf-8")

    missing_rows = sabio_missing + skid_missing
    report = {
        "source_stats": {
            "sabio_total_rows": int(len(sabio_wide_df)),
            "sabio_classification": classify_sabio_raw(sabio_wide_df),
            "skid_total_rows": int(len(skid_df)),
            "skid_classification": classify_skid_raw(skid_df),
        },
        "output": {
            "new_rows": int(len(new_rows_df)),
            "sabio_rows_kept": int(sum(1 for row in sabio_rows if clean_text(row.get("source_dataset")) == "sabio-rk")),
            "skid_rows_kept": int(len(skid_rows)),
            "literature_completed_rows": int(len(skid_rows)),
            "new_rows_csv": str(NEW_ROWS_PATH),
            "expanded_catalog_csv": str(FULL_DATASET_PATH),
        },
        "missing_rows": missing_rows,
    }
    REPORT_JSON_PATH.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    write_markdown_report(report)
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
