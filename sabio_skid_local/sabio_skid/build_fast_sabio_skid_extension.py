from __future__ import annotations

import json
import math
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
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

UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb"
USER_AGENT = "codex-fast-sabio-skid-extension/1.0"

session = requests.Session()
session.headers.update({"User-Agent": USER_AGENT})
uniprot_cache: dict[str, dict[str, str]] = {}


def clean_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    if text.lower() in {"nan", "null", "none"}:
        return ""
    return text


def normalize_name(value: Any) -> str:
    return re.sub(r"\s+", " ", clean_text(value)).strip().lower()


def split_ec_levels(ec: str) -> tuple[str, str]:
    value = clean_text(ec)
    parts = value.split(".")
    level3 = ".".join(parts[:3]) if len(parts) >= 3 else value
    level4 = ".".join(parts[:4]) if len(parts) >= 4 else value
    return level3, level4


def parse_pmids(value: Any) -> list[str]:
    text = clean_text(value)
    if not text:
        return []
    return sorted(set(re.findall(r"[0-9]{5,9}", text)))


def read_csv_flexible(path: Path) -> pd.DataFrame:
    encodings = ["utf-8", "utf-8-sig", "latin-1", "cp1252"]
    last_error: Exception | None = None
    for encoding in encodings:
        try:
            return pd.read_csv(path, dtype=str, encoding=encoding).fillna("")
        except Exception as exc:
            last_error = exc
    if last_error:
        raise last_error
    raise RuntimeError(f"Failed to read {path}")


def fetch_uniprot_record(accession: str) -> dict[str, str]:
    key = clean_text(accession).upper()
    if not key:
        return {"sequence": "", "protein_name": "", "organism": ""}
    if key in uniprot_cache:
        return uniprot_cache[key]

    record = {"sequence": "", "protein_name": "", "organism": ""}
    try:
        response = session.get(f"{UNIPROT_BASE}/{key}.json", timeout=30)
        response.raise_for_status()
        data = response.json()
        record["sequence"] = clean_text(((data.get("sequence") or {}).get("value")))

        protein_description = data.get("proteinDescription") or {}
        recommended = protein_description.get("recommendedName") or {}
        full_name = recommended.get("fullName") or {}
        if full_name:
            record["protein_name"] = clean_text(full_name.get("value"))

        organism = data.get("organism") or {}
        record["organism"] = clean_text(organism.get("scientificName"))
    except Exception:
        pass

    uniprot_cache[key] = record
    return record


def classify_sabio_raw(sabio_df: pd.DataFrame) -> dict[str, int]:
    stats = Counter()
    for row in sabio_df.to_dict(orient="records"):
        substrate = clean_text(row.get("Substrate"))
        product = clean_text(row.get("Product"))
        enzyme = clean_text(row.get("UniProtKB_AC")) or clean_text(row.get("Enzyme")) or clean_text(row.get("ECNumber"))
        if substrate and product and enzyme:
            stats["complete"] += 1
        elif substrate and enzyme and not product:
            stats["missing_product"] += 1
        elif product and enzyme and not substrate:
            stats["missing_substrate"] += 1
        elif substrate and product and not enzyme:
            stats["missing_enzyme"] += 1
        else:
            stats["other"] += 1
    return dict(stats)


def classify_skid_raw(skid_df: pd.DataFrame) -> dict[str, int]:
    stats = Counter()
    for row in skid_df.to_dict(orient="records"):
        substrate = clean_text(row.get("Substrate_SMILES")) or clean_text(row.get("Substrate"))
        enzyme = clean_text(row.get("UniProt_ID")) or clean_text(row.get("EC_number"))
        product = ""
        if substrate and enzyme and product:
            stats["complete"] += 1
        elif substrate and enzyme and not product:
            stats["missing_product"] += 1
        elif product and enzyme and not substrate:
            stats["missing_substrate"] += 1
        elif substrate and product and not enzyme:
            stats["missing_enzyme"] += 1
        else:
            stats["other"] += 1
    return dict(stats)


def load_skid_rows() -> pd.DataFrame:
    kcat_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="kcat_dataset", dtype=str).fillna("")
    km_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="Km_dataset", dtype=str).fillna("")
    return pd.concat([kcat_df, km_df], ignore_index=True).fillna("")


def build_sabio_source_map(sabio_df: pd.DataFrame) -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    for row in sabio_df.to_dict(orient="records"):
        entry_id = clean_text(row.get("EntryID"))
        if not entry_id:
            continue
        pmids = parse_pmids(row.get("PubMedID"))
        mapping[entry_id] = {
            "source_paper_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmids[0]}/" if pmids else "",
            "enzyme_name": clean_text(row.get("Enzyme")),
            "product_name": clean_text(row.get("Product")),
            "substrate_name": clean_text(row.get("Substrate")),
            "reaction_equation": clean_text(row.get("Reaction.equation")),
        }
    return mapping


def build_catalog_baseline(catalog_df: pd.DataFrame) -> tuple[set[tuple[str, str]], set[tuple[str, str, str]]]:
    chemistry_pairs: set[tuple[str, str]] = set()
    exact_triplets: set[tuple[str, str, str]] = set()
    for row in catalog_df.to_dict(orient="records"):
        substrate = clean_text(row.get("substrate_smiles"))
        product = clean_text(row.get("product_smiles"))
        sequence = clean_text(row.get("resolved_sequence"))
        if substrate and product:
            chemistry_pairs.add((substrate, product))
        if substrate and product and sequence:
            exact_triplets.add((substrate, sequence, product))
    return chemistry_pairs, exact_triplets


def build_sabio_rows(
    direct_df: pd.DataFrame,
    source_map: dict[str, dict[str, str]],
    exact_catalog_triplets: set[tuple[str, str, str]],
    catalog_columns: list[str],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    kept: list[dict[str, str]] = []
    audits: list[dict[str, str]] = []
    missing: list[dict[str, str]] = []
    seen_triplets: set[tuple[str, str, str]] = set()

    sabio_direct = direct_df.loc[direct_df["source_dataset"].astype(str).eq("sabio-rk")].copy().fillna("")

    for row in sabio_direct.to_dict(orient="records"):
        reaction_id = clean_text(row.get("reaction_id_raw"))
        accession = clean_text(row.get("resolved_uniprot")) or clean_text(row.get("uniprot_primary"))
        substrate = clean_text(row.get("substrate_smiles"))
        product = clean_text(row.get("product_smiles"))

        if not accession:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": reaction_id,
                    "missing_type": "enzyme_sequence",
                    "reason": "No UniProt accession in the SABIO direct row.",
                }
            )
            continue

        if not substrate or not product:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": reaction_id,
                    "missing_type": "reaction_smiles",
                    "reason": "Substrate or product SMILES missing in the SABIO direct row.",
                }
            )
            continue

        uniprot_record = fetch_uniprot_record(accession)
        sequence = clean_text(uniprot_record.get("sequence"))
        if not sequence:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": reaction_id,
                    "missing_type": "enzyme_sequence",
                    "reason": f"Failed to fetch UniProt sequence for {accession}.",
                }
            )
            continue

        triplet_key = (substrate, sequence, product)
        if triplet_key in exact_catalog_triplets:
            missing.append(
                {
                    "source": "SABIO",
                    "entry_id": reaction_id,
                    "missing_type": "deduped_against_catalog",
                    "reason": "Exact substrate-sequence-product triplet already present in the sequence-backed catalog subset.",
                }
            )
            continue

        if triplet_key in seen_triplets:
            continue
        seen_triplets.add(triplet_key)

        level3, level4 = split_ec_levels(clean_text(row.get("ecnumber")))
        source_info = source_map.get(reaction_id, {})
        new_row = {column: clean_text(row.get(column)) for column in catalog_columns}
        new_row.update(
            {
                "supervision_tier": clean_text(row.get("supervision_tier")) or "direct",
                "source_origin": "sabio",
                "source_dataset": "sabio-rk",
                "source_role": clean_text(row.get("source_role")) or "direct_external_aux",
                "has_sequence": "True",
                "ecnumber": clean_text(row.get("ecnumber")),
                "ec_level3": level3,
                "ec_level4": level4,
                "substrate_smiles": substrate,
                "product_smiles": product,
                "enzyme": clean_text(row.get("enzyme")) or "0",
                "reaction": clean_text(row.get("reaction")) or "0",
                "uniprot_primary": accession,
                "sequence_source": "uniprot",
                "structure_index": clean_text(row.get("structure_index")) or "-1",
                "reaction_id_raw": reaction_id,
                "entry_id": reaction_id,
                "uniprot_all": clean_text(row.get("uniprot_all")) or accession,
                "enzyme_proxy": source_info.get("enzyme_name") or clean_text(uniprot_record.get("protein_name")) or accession,
                "protein_link_status": "uniprot_sequence_resolved",
                "resolved_sequence": sequence,
                "resolved_sequence_source": "UniProt",
                "resolved_uniprot": accession,
                "cross_source_completion_status": "sabio_sequence_completed",
            }
        )
        kept.append(new_row)
        audits.append(
            {
                "source": "SABIO",
                "entry_id": reaction_id,
                "uniprot_primary": accession,
                "enzyme_name": source_info.get("enzyme_name") or clean_text(uniprot_record.get("protein_name")),
                "ec_number": clean_text(row.get("ecnumber")),
                "substrate_smiles": substrate,
                "product_smiles": product,
                "source_paper_url": source_info.get("source_paper_url", ""),
                "reaction_equation": source_info.get("reaction_equation", ""),
            }
        )

    return kept, audits, missing


def write_markdown_report(report: dict[str, Any]) -> None:
    missing_rows = report["missing_rows"]
    lines = [
        f"# SABIO + SKiD 扩展报告 ({DATE_STAMP})",
        "",
        "## 原始来源统计",
        "",
        f"- SABIO 原始聚合行: {report['source_stats']['sabio_total_rows']}",
        f"- SABIO 完整: {report['source_stats']['sabio_classification'].get('complete', 0)}",
        f"- SABIO 缺 product: {report['source_stats']['sabio_classification'].get('missing_product', 0)}",
        f"- SKiD 原始行: {report['source_stats']['skid_total_rows']}",
        f"- SKiD 缺 product: {report['source_stats']['skid_classification'].get('missing_product', 0)}",
        "",
        "## 最终新增",
        "",
        f"- 新增总量: {report['output']['new_rows']}",
        f"- 来自 SABIO: {report['output']['sabio_rows_kept']}",
        f"- 来自 SKiD: {report['output']['skid_rows_kept']}",
        f"- 文献补全数量: {report['output']['literature_completed_rows']}",
        "",
        "## 说明",
        "",
        "- 最终 CSV 严格沿用 catalog 的 31 列顺序，不新增字段。",
        "- `enzyme_name` 与 `source_paper_url` 因 catalog 无对应列，保留在 JSON 报告的审计区。",
        "- 本轮严格扩展仅接收 SABIO 中已具备 substrate/product SMILES 且能解析 UniProt sequence 的行。",
        "- 去重按 `(substrate_smiles, enzyme_sequence, product_smiles)` 执行；由于 catalog 主体缺少 sequence，精确 triplet 去重只能覆盖 sequence-backed 子集。",
        "- SKiD 已纳入完整度统计，但其主表天然缺 product，本轮未做大规模论文级补全，因此未产生新增行。",
        "",
        "## 未补全示例",
        "",
    ]
    for item in missing_rows[:30]:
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
    _, exact_catalog_triplets = build_catalog_baseline(catalog_df)
    sabio_source_map = build_sabio_source_map(sabio_wide_df)

    sabio_rows, sabio_audit, sabio_missing = build_sabio_rows(
        direct_df=direct_df,
        source_map=sabio_source_map,
        exact_catalog_triplets=exact_catalog_triplets,
        catalog_columns=catalog_columns,
    )

    new_rows_df = pd.DataFrame(sabio_rows).reindex(columns=catalog_columns)
    new_rows_df.to_csv(NEW_ROWS_PATH, index=False, encoding="utf-8")

    full_df = pd.concat([catalog_df.reindex(columns=catalog_columns), new_rows_df], ignore_index=True)
    full_df.to_csv(FULL_DATASET_PATH, index=False, encoding="utf-8")

    missing_rows: list[dict[str, str]] = list(sabio_missing)
    missing_rows.append(
        {
            "source": "SKiD",
            "entry_id": "",
            "missing_type": "product_smiles",
            "reason": "SKiD main tables provide substrate + UniProt/EC but do not provide product; no large-scale literature completion was accepted in this strict pass.",
        }
    )

    report = {
        "source_stats": {
            "sabio_total_rows": int(len(sabio_wide_df)),
            "sabio_classification": classify_sabio_raw(sabio_wide_df),
            "skid_total_rows": int(len(skid_df)),
            "skid_classification": classify_skid_raw(skid_df),
        },
        "output": {
            "new_rows": int(len(new_rows_df)),
            "sabio_rows_kept": int(len(new_rows_df)),
            "skid_rows_kept": 0,
            "literature_completed_rows": 0,
            "new_rows_csv": str(NEW_ROWS_PATH),
            "expanded_catalog_csv": str(FULL_DATASET_PATH),
        },
        "audit_rows": sabio_audit,
        "missing_rows": missing_rows,
    }
    REPORT_JSON_PATH.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    write_markdown_report(report)
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
