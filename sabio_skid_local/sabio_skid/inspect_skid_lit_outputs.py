from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


base = Path(r"C:\Users\YangLu\Desktop\data scraping")

new_csv = base / "skid_literature_completed_new_rows_2026-03-31.csv"
full_csv = base / "selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-03-31.csv"
report_md = base / "skid_literature_completion_report_2026-03-31.md"
report_json = base / "skid_literature_completion_report_2026-03-31.json"

new_df = pd.read_csv(new_csv)
full_df = pd.read_csv(full_csv)
report = json.loads(report_json.read_text(encoding="utf-8"))
md_lines = report_md.read_text(encoding="utf-8").splitlines()

summary = {
    "new_csv_rows": int(len(new_df)),
    "full_csv_rows": int(len(full_df)),
    "report_json_audit_rows": int(len(report.get("audit_rows", []))),
    "report_json_missing_rows": int(len(report.get("missing_rows", []))),
    "report_md_lines": int(len(md_lines)),
    "report_output": report.get("output", {}),
}

print(json.dumps(summary, ensure_ascii=False, indent=2))
