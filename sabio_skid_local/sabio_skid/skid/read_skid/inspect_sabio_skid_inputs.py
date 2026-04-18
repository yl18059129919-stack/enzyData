from __future__ import annotations

import json
from pathlib import Path
import sys

import pandas as pd


BASE_DIR = Path(r"C:\Users\YangLu\Desktop\data scraping")
CATALOG_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\selectivity_moe_trainable_catalog.csv")
EXTERNAL_DIRECT_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\trainable_external_direct.csv")
SKID_MAIN_PATH = Path(r"E:\enzyml_data\skid\dataset\Main_dataset_v1.xlsx")
SKID_SUPP_PATH = Path(r"E:\enzyml_data\skid\dataset\SKiD_supplementary_datasets_v1.xlsx")
SKID_README_PATH = Path(r"E:\enzyml_data\skid\dataset\README.md")


def summarize_csv(path: Path) -> dict:
    df = pd.read_csv(path)
    return {
        "path": str(path),
        "rows": int(len(df)),
        "columns": list(df.columns),
        "sample": df.head(3).fillna("").to_dict(orient="records"),
    }


def summarize_workbook(path: Path) -> dict:
    xls = pd.ExcelFile(path)
    sheets: list[dict] = []
    for sheet_name in xls.sheet_names:
        df = pd.read_excel(path, sheet_name=sheet_name, nrows=3)
        sheets.append(
            {
                "sheet_name": sheet_name,
                "columns": list(df.columns),
                "sample_rows": df.fillna("").to_dict(orient="records"),
            }
        )
    return {
        "path": str(path),
        "sheet_names": list(xls.sheet_names),
        "sheets": sheets,
    }


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    report = {
        "catalog": summarize_csv(CATALOG_PATH),
        "external_direct": summarize_csv(EXTERNAL_DIRECT_PATH),
        "skid_main": summarize_workbook(SKID_MAIN_PATH),
        "skid_supplementary": summarize_workbook(SKID_SUPP_PATH),
        "skid_readme_head": SKID_README_PATH.read_text(encoding="utf-8").splitlines()[:30],
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
