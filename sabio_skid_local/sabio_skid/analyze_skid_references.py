from __future__ import annotations

import ast
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd


SKID_MAIN_PATH = Path(r"E:\enzyml_data\skid\dataset\Main_dataset_v1.xlsx")
OUTPUT_PATH = Path(r"C:\Users\YangLu\Desktop\data scraping\skid_reference_analysis_2026-03-31.json")


DOI_PATTERN = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Z0-9]+\b", re.IGNORECASE)
PMID_PATTERN = re.compile(r"PMID[:\s]*([0-9]{5,9})", re.IGNORECASE)
YEAR_PATTERN = re.compile(r"\b(19|20)\d{2}\b")


def clean_text(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"nan", "none", "null"}:
        return ""
    return text


def normalize_space(text: str) -> str:
    return re.sub(r"\s+", " ", clean_text(text)).strip()


def parse_reference_blob(raw: object) -> list[dict[str, str]]:
    text = clean_text(raw)
    if not text:
        return []

    citations: list[str] = []
    try:
        parsed = ast.literal_eval(text)
        if isinstance(parsed, dict):
            citations = [normalize_space(v) for v in parsed.values() if clean_text(v)]
        elif isinstance(parsed, (list, tuple)):
            citations = [normalize_space(v) for v in parsed if clean_text(v)]
        else:
            citations = [normalize_space(text)]
    except Exception:
        citations = [normalize_space(text)]

    records: list[dict[str, str]] = []
    for citation in citations:
        pmid_match = PMID_PATTERN.search(citation)
        doi_match = DOI_PATTERN.search(citation)
        year_matches = YEAR_PATTERN.findall(citation)
        year = ""
        year_scan = re.search(r"\b((?:19|20)\d{2})\b", citation)
        if year_scan:
            year = year_scan.group(1)

        title = citation
        if "PMID:" in title:
            title = title.split("PMID:", 1)[0].strip(" ,;")
        title = DOI_PATTERN.sub("", title).strip(" ,;")

        records.append(
            {
                "citation_raw": citation,
                "pmid": pmid_match.group(1) if pmid_match else "",
                "doi": doi_match.group(0) if doi_match else "",
                "year": year,
                "title_guess": title,
            }
        )
    return records


def load_skid() -> pd.DataFrame:
    kcat_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="kcat_dataset", dtype=str).fillna("")
    km_df = pd.read_excel(SKID_MAIN_PATH, sheet_name="Km_dataset", dtype=str).fillna("")
    kcat_df["__sheet__"] = "kcat_dataset"
    km_df["__sheet__"] = "Km_dataset"
    return pd.concat([kcat_df, km_df], ignore_index=True).fillna("")


def main() -> None:
    skid_df = load_skid()
    total_rows = int(len(skid_df))

    rows_with_ref = 0
    rows_with_pmid = 0
    rows_with_doi = 0
    rows_with_any_id = 0

    pmid_counts: Counter[str] = Counter()
    doi_counts: Counter[str] = Counter()
    citation_counts: Counter[str] = Counter()
    grouped_examples: dict[str, list[dict[str, str]]] = defaultdict(list)

    unresolved_examples: list[dict[str, str]] = []

    for row in skid_df.to_dict(orient="records"):
        references = parse_reference_blob(row.get("References"))
        if references:
            rows_with_ref += 1

        row_pmids = sorted({item["pmid"] for item in references if item["pmid"]})
        row_dois = sorted({item["doi"] for item in references if item["doi"]})
        if row_pmids:
            rows_with_pmid += 1
        if row_dois:
            rows_with_doi += 1
        if row_pmids or row_dois:
            rows_with_any_id += 1

        for item in references:
            citation_key = item["pmid"] or item["doi"] or item["title_guess"][:180]
            if not citation_key:
                continue
            citation_counts[citation_key] += 1
            if item["pmid"]:
                pmid_counts[item["pmid"]] += 1
                group_key = f"pmid:{item['pmid']}"
            elif item["doi"]:
                doi_counts[item["doi"]] += 1
                group_key = f"doi:{item['doi']}"
            else:
                group_key = f"title:{item['title_guess'][:180]}"

            if len(grouped_examples[group_key]) < 5:
                grouped_examples[group_key].append(
                    {
                        "entry_id": clean_text(row.get("Entry_ID")),
                        "sheet": clean_text(row.get("__sheet__")),
                        "substrate": clean_text(row.get("Substrate")),
                        "substrate_smiles": clean_text(row.get("Substrate_SMILES")),
                        "uniprot_id": clean_text(row.get("UniProt_ID")),
                        "ec_number": clean_text(row.get("EC_number")),
                        "reference": item["citation_raw"],
                    }
                )

        if references and not (row_pmids or row_dois) and len(unresolved_examples) < 20:
            unresolved_examples.append(
                {
                    "entry_id": clean_text(row.get("Entry_ID")),
                    "sheet": clean_text(row.get("__sheet__")),
                    "reference_raw": clean_text(row.get("References")),
                }
            )

    top_pmids = [
        {
            "pmid": pmid,
            "count": count,
            "examples": grouped_examples[f"pmid:{pmid}"],
        }
        for pmid, count in pmid_counts.most_common(30)
    ]
    top_dois = [
        {
            "doi": doi,
            "count": count,
            "examples": grouped_examples[f"doi:{doi}"],
        }
        for doi, count in doi_counts.most_common(30)
    ]
    top_unresolved = [
        {
            "citation_key": key,
            "count": count,
            "examples": grouped_examples[f"title:{key}"],
        }
        for key, count in citation_counts.most_common(30)
        if not key.startswith("10.") and not key.isdigit()
    ]

    report = {
        "total_rows": total_rows,
        "rows_with_references": rows_with_ref,
        "rows_with_pmid": rows_with_pmid,
        "rows_with_doi": rows_with_doi,
        "rows_with_any_identifier": rows_with_any_id,
        "unique_pmids": len(pmid_counts),
        "unique_dois": len(doi_counts),
        "top_pmids": top_pmids,
        "top_dois": top_dois,
        "top_unresolved_citations": top_unresolved[:20],
        "unresolved_examples": unresolved_examples,
    }

    OUTPUT_PATH.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
