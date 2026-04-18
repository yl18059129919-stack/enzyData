from __future__ import annotations

from pathlib import Path

import pandas as pd


paths = [
    Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\selectivity_moe_trainable_catalog.csv"),
    Path(r"C:\Users\YangLu\Desktop\data scraping\selectivity_moe_trainable_catalog_expanded_sabio_skid_2026-03-31.csv"),
    Path(r"C:\Users\YangLu\Desktop\data scraping\selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-03-31.csv"),
]

for path in paths:
    df = pd.read_csv(path, dtype=str).fillna("")
    print(f"{path} -> rows={len(df)} cols={len(df.columns)}")
