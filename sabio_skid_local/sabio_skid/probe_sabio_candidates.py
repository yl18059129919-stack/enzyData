from __future__ import annotations

from pathlib import Path

import pandas as pd


SABIO_WIDE_PATH = Path(r"E:\enzyml_data\sabio\output\sabio_type_wide.csv")

queries = [
    {"uniprot": "P00327", "ec": "1.1.1.1", "substrate": "4-amino-1-butanol"},
    {"uniprot": "Q1QUN7", "ec": "1.1.1.203", "substrate": "beta-D-glucuronate"},
    {"uniprot": "P56216", "ec": "1.1.3.38", "substrate": "vanillyl alcohol"},
    {"uniprot": "P56216", "ec": "1.1.3.38", "substrate": "eugenol"},
]

for encoding in ["utf-8", "utf-8-sig", "latin-1", "cp1252"]:
    try:
        df = pd.read_csv(SABIO_WIDE_PATH, dtype=str, encoding=encoding).fillna("")
        break
    except Exception:
        df = None
if df is None:
    raise RuntimeError("failed to read SABIO wide csv")
print("rows", len(df))
print("columns", list(df.columns))

for query in queries:
    hit = df[
        (
            df.get("UniProtKB_AC", "").astype(str).str.upper().eq(query["uniprot"])
            | df.get("ECNumber", "").astype(str).eq(query["ec"])
        )
        & df.get("Substrate", "").astype(str).str.contains(query["substrate"], case=False, regex=False)
    ]
    print("---")
    print(query)
    print("hits", len(hit))
    if len(hit):
        print(hit[["EntryID", "UniProtKB_AC", "ECNumber", "Substrate", "Product", "Enzyme"]].head(20).to_string(index=False))
