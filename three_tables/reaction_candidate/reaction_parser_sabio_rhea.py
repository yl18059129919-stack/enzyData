#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import json
import os
import re
from typing import Any, Dict, List, Tuple

import pandas as pd


# =========================
# Config
# =========================
INPUT_FILE = r"C:\Users\YangLu\Desktop\data scraping\enzyme_registry_final.csv"
OUTPUT_FILE = r"C:\Users\YangLu\parsed_reactions.csv"
SOURCE_TYPE = "SABIO"  # "SABIO" or "RHEA"
MAX_ROWS = 10000
PROGRESS_EVERY = 1000


def info(msg: str) -> None:
    print(f"[info] {msg}")


def warning(msg: str) -> None:
    print(f"[warning] {msg}")


def detect_separator(file_path: str) -> str:
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".tsv":
        return "\t"
    if ext == ".csv":
        return ","

    try:
        with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                if "\t" in s:
                    return "\t"
                if "," in s:
                    return ","
                break
    except OSError:
        return ","

    return ","


def normalize_text(v: Any) -> str:
    if v is None:
        return ""
    return str(v).strip()


def read_table(file_path: str, max_rows: int) -> pd.DataFrame:
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Input file not found: {file_path}")

    sep = detect_separator(file_path)
    info(f"Detected separator: {repr(sep)}")

    df = pd.read_csv(file_path, sep=sep, dtype=str, keep_default_na=False, nrows=max_rows)
    df.columns = [str(c).strip() for c in df.columns]
    info(f"Loaded rows: {len(df)}")
    info(f"Columns: {', '.join(df.columns)}")
    return df


def get_first_present_value(row: pd.Series, candidates: List[str]) -> str:
    for col in candidates:
        if col in row.index:
            val = normalize_text(row[col])
            if val:
                return val
    return ""


def normalize_reaction(reaction_str: str) -> str:
    s = normalize_text(reaction_str)
    if not s:
        return ""

    # Normalize all supported arrows/equilibrium symbols into =>
    s = s.replace("<=>", "=>")
    s = s.replace(">>", "=>")
    s = s.replace("→", "=>")
    s = s.replace("=", "=>")

    s = re.sub(r"\s*=>\s*", " => ", s)
    s = re.sub(r"\s*\+\s*", " + ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def split_compounds(side: str) -> List[str]:
    side = normalize_text(side)
    if not side:
        return []
    parts = re.split(r"\s*[+;,]\s*", side)
    return [p.strip() for p in parts if p and p.strip()]


def extract_reaction_components(reaction_str: str) -> Dict[str, List[str]]:
    standardized = normalize_reaction(reaction_str)
    if not standardized:
        return {"substrates": [], "products": []}

    if "=>" not in standardized:
        return {"substrates": split_compounds(standardized), "products": []}

    left, right = standardized.split("=>", 1)
    return {
        "substrates": split_compounds(left),
        "products": split_compounds(right),
    }


def parse_rows(df: pd.DataFrame, source_type: str) -> List[Dict[str, Any]]:
    source_dataset = normalize_text(source_type).upper() or "UNKNOWN"

    reaction_id_candidates = [
        "reaction_id_raw",
        "reaction_id",
        "Reaction ID",
        "id",
        "ID",
        "EntryID",
        "RHEA_ID",
    ]
    reaction_candidates = [
        "reaction",
        "Reaction",
        "equation",
        "Equation",
        "reaction_equation",
    ]
    ec_candidates = ["ec", "EC", "ec_number", "EC Number", "enzyme_ec"]
    uniprot_candidates = [
        "uniprot",
        "UniProt",
        "uniprot_id",
        "uniprot_accession",
        "UniProtKB",
    ]

    out: List[Dict[str, Any]] = []
    total = len(df)

    for i, (_, row) in enumerate(df.iterrows(), start=1):
        try:
            reaction_id_raw = get_first_present_value(row, reaction_id_candidates)
            reaction_raw = get_first_present_value(row, reaction_candidates)
            ec = get_first_present_value(row, ec_candidates)
            uniprot = get_first_present_value(row, uniprot_candidates)

            reaction = normalize_reaction(reaction_raw)
            if not reaction:
                warning(f"Row {i}: missing/empty reaction")

            comp = extract_reaction_components(reaction)

            rec = {
                "source_dataset": source_dataset,
                "reaction_id_raw": reaction_id_raw,
                "reaction": reaction,
                "ec": ec,
                "uniprot": uniprot,
                "substrates": comp["substrates"],
                "products": comp["products"],
            }
            out.append(rec)
        except Exception as exc:
            warning(f"Row {i}: parse failed: {exc}")

        if i % PROGRESS_EVERY == 0 or i == total:
            info(f"Processed {i}/{total}")

    return out


def records_to_csv_df(records: List[Dict[str, Any]]) -> pd.DataFrame:
    rows: List[Dict[str, str]] = []
    for r in records:
        rows.append(
            {
                "source_dataset": normalize_text(r.get("source_dataset", "")),
                "reaction_id_raw": normalize_text(r.get("reaction_id_raw", "")),
                "reaction": normalize_text(r.get("reaction", "")),
                "ec": normalize_text(r.get("ec", "")),
                "uniprot": normalize_text(r.get("uniprot", "")),
                "substrates": ";".join(r.get("substrates", [])),
                "products": ";".join(r.get("products", [])),
            }
        )

    return pd.DataFrame(
        rows,
        columns=[
            "source_dataset",
            "reaction_id_raw",
            "reaction",
            "ec",
            "uniprot",
            "substrates",
            "products",
        ],
    )


def json_output_path(csv_path: str) -> str:
    base, _ = os.path.splitext(csv_path)
    return f"{base}.json"


def write_outputs(records: List[Dict[str, Any]], output_csv: str) -> None:
    out_dir = os.path.dirname(output_csv)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    df_out = records_to_csv_df(records)
    df_out.to_csv(output_csv, index=False, encoding="utf-8")

    out_json = json_output_path(output_csv)
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(records, f, ensure_ascii=False, indent=2)

    info(f"CSV written: {output_csv}")
    info(f"JSON written: {out_json}")
    info(f"Output rows: {len(df_out)}")


def main() -> None:
    info("Starting reaction parser")
    info(f"SOURCE_TYPE={SOURCE_TYPE}")
    info(f"INPUT_FILE={INPUT_FILE}")
    info(f"OUTPUT_FILE={OUTPUT_FILE}")
    info(f"MAX_ROWS={MAX_ROWS}")

    df = read_table(INPUT_FILE, MAX_ROWS)
    records = parse_rows(df, SOURCE_TYPE)
    write_outputs(records, OUTPUT_FILE)

    info("Done")


if __name__ == "__main__":
    main()
