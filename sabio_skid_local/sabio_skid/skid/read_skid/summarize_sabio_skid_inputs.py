from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd


SKID_MAIN_PATH = Path(r"E:\enzyml_data\skid\dataset\Main_dataset_v1.xlsx")
SKID_SUPP_PATH = Path(r"E:\enzyml_data\skid\dataset\SKiD_supplementary_datasets_v1.xlsx")
EXTERNAL_DIRECT_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\trainable_external_direct.csv")


def workbook_summary(path: Path) -> dict:
    xls = pd.ExcelFile(path)
    sheet_summaries = []
    for sheet_name in xls.sheet_names:
        df = pd.read_excel(path, sheet_name=sheet_name, nrows=50)
        lower_columns = [str(col).strip().lower() for col in df.columns]
        sheet_summaries.append(
            {
                "sheet_name": sheet_name,
                "columns": list(df.columns),
                "has_product_like_column": any("product" in col for col in lower_columns),
                "has_reaction_like_column": any("reaction" in col for col in lower_columns),
                "has_substrate_like_column": any("substrate" in col for col in lower_columns),
                "has_sequence_like_column": any("sequence" in col for col in lower_columns),
                "has_uniprot_like_column": any("uniprot" in col for col in lower_columns),
                "sample": df.fillna("").head(2).to_dict(orient="records"),
            }
        )
    return {
        "path": str(path),
        "sheet_names": list(xls.sheet_names),
        "sheets": sheet_summaries,
    }


def external_direct_summary(path: Path) -> dict:
    df = pd.read_csv(path)
    return {
        "rows": int(len(df)),
        "unique_uniprot_primary": int(df["uniprot_primary"].fillna("").astype(str).replace("", pd.NA).dropna().nunique()),
        "rows_with_uniprot_primary": int(df["uniprot_primary"].fillna("").astype(str).ne("").sum()),
        "rows_with_resolved_sequence": int(df["resolved_sequence"].fillna("").astype(str).ne("").sum()),
        "rows_with_reaction_id_raw": int(df["reaction_id_raw"].fillna("").astype(str).ne("").sum()),
        "source_dataset_counts": df["source_dataset"].fillna("").value_counts().to_dict(),
    }


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    report = {
        "external_direct": external_direct_summary(EXTERNAL_DIRECT_PATH),
        "skid_main": workbook_summary(SKID_MAIN_PATH),
        "skid_supplementary": workbook_summary(SKID_SUPP_PATH),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
