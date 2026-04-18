import argparse
import ast
import json
from pathlib import Path

import pandas as pd


ENZYME_REQUIRED = [
    "enzyme_registry_id",
    "uniprot_primary",
    "uniprot_all",
    "ecnumber_raw",
    "ec_level3",
    "ec_level4",
    "sequence",
    "sequence_length",
    "protein_link_status",
]

REACTION_REQUIRED = [
    "reaction_link_id",
    "enzyme_registry_id",
    "reaction",
    "ecnumber",
    "substrate_smiles",
    "product_smiles",
    "link_key",
    "pair_status",
    "smiles_valid_status",
    "cross_source_completion_status",
]

SITE_REQUIRED = [
    "enzyme_registry_id",
    "reaction",
    "ecnumber",
    "substrate_smiles",
    "product_smiles",
    "candidate_sites",
    "true_site",
    "n_candidates",
    "has_sequence",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate pipeline QA report for three core tables.")
    parser.add_argument("--root", default="C:/Users/YangLu")
    parser.add_argument("--enzyme", default="enzyme_registry_v4.csv")
    parser.add_argument("--reaction", default="reaction_linkage_enriched_v4.csv")
    parser.add_argument("--site", default="site_selectivity_samples_v4.csv")
    parser.add_argument("--out", default="pipeline_qa_report.json")
    return parser.parse_args()


def load_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def missing_columns(df: pd.DataFrame, required: list[str]) -> list[str]:
    return [c for c in required if c not in df.columns]


def empty_ratio(df: pd.DataFrame, col: str) -> float:
    if col not in df.columns or len(df) == 0:
        return 1.0
    s = df[col].astype(str).str.strip()
    return float((s == "").sum() / len(df))


def parse_candidates(raw: str) -> list[int]:
    text = str(raw).strip()
    if text == "":
        return []

    if ";" in text and "[" not in text and "]" not in text:
        out = []
        for part in text.split(";"):
            p = part.strip()
            if p == "":
                continue
            try:
                out.append(int(p))
            except Exception:
                return []
        return out

    try:
        parsed = ast.literal_eval(text)
        if isinstance(parsed, list):
            return [int(x) for x in parsed]
    except Exception:
        return []
    return []


def main() -> None:
    args = parse_args()
    root = Path(args.root)

    enzyme_path = root / args.enzyme
    reaction_path = root / args.reaction
    site_path = root / args.site

    enzyme_df = load_csv(enzyme_path)
    reaction_df = load_csv(reaction_path)
    site_df = load_csv(site_path)

    report: dict[str, object] = {
        "files": {
            "enzyme": str(enzyme_path),
            "reaction": str(reaction_path),
            "site": str(site_path),
        },
        "shape": {
            "enzyme": [int(enzyme_df.shape[0]), int(enzyme_df.shape[1])],
            "reaction": [int(reaction_df.shape[0]), int(reaction_df.shape[1])],
            "site": [int(site_df.shape[0]), int(site_df.shape[1])],
        },
        "schema": {
            "enzyme_missing": missing_columns(enzyme_df, ENZYME_REQUIRED),
            "reaction_missing": missing_columns(reaction_df, REACTION_REQUIRED),
            "site_missing": missing_columns(site_df, SITE_REQUIRED),
        },
    }

    enzyme_ids = set(
        enzyme_df.get("enzyme_registry_id", pd.Series(dtype=str)).astype(str).str.strip().replace("", pd.NA).dropna()
    )
    reaction_ids = set(
        reaction_df.get("enzyme_registry_id", pd.Series(dtype=str)).astype(str).str.strip().replace("", pd.NA).dropna()
    )
    site_ids = set(
        site_df.get("enzyme_registry_id", pd.Series(dtype=str)).astype(str).str.strip().replace("", pd.NA).dropna()
    )

    unresolved_smiles_ratio = 0.0
    if "smiles_valid_status" in reaction_df.columns and len(reaction_df) > 0:
        unresolved_smiles_ratio = float(
            reaction_df["smiles_valid_status"].astype(str).str.upper().eq("UNRESOLVED").sum() / len(reaction_df)
        )

    link_key_dup = 0
    if "link_key" in reaction_df.columns:
        link_key_dup = int(reaction_df["link_key"].astype(str).duplicated().sum())

    true_in_candidates = 0
    parse_fail = 0
    valid_rows = 0
    for _, row in site_df.iterrows():
        cands = parse_candidates(str(row.get("candidate_sites", "")))
        if not cands:
            parse_fail += 1
            continue
        valid_rows += 1
        try:
            true_site = int(str(row.get("true_site", "")).strip())
        except Exception:
            continue
        if true_site in cands:
            true_in_candidates += 1

    true_in_candidates_ratio = float(true_in_candidates / valid_rows) if valid_rows else 0.0

    n_candidates_lt2 = 0
    if "n_candidates" in site_df.columns:
        n = pd.to_numeric(site_df["n_candidates"], errors="coerce")
        n_candidates_lt2 = int((n < 2).fillna(True).sum())

    has_sequence_ratio = 0.0
    if "has_sequence" in site_df.columns and len(site_df) > 0:
        has_sequence_ratio = float(site_df["has_sequence"].astype(str).str.lower().isin(["1", "true", "yes"]).sum() / len(site_df))

    report["quality"] = {
        "enzyme_registry_id_duplicates": int(enzyme_df.get("enzyme_registry_id", pd.Series(dtype=str)).duplicated().sum()) if "enzyme_registry_id" in enzyme_df.columns else None,
        "reaction_link_key_duplicates": link_key_dup,
        "reaction_unresolved_smiles_ratio": unresolved_smiles_ratio,
        "site_true_site_in_candidate_ratio": true_in_candidates_ratio,
        "site_candidate_parse_fail_rows": parse_fail,
        "site_n_candidates_lt2_rows": n_candidates_lt2,
        "site_has_sequence_ratio": has_sequence_ratio,
        "enzyme_uniprot_primary_empty_ratio": empty_ratio(enzyme_df, "uniprot_primary"),
        "enzyme_sequence_empty_ratio": empty_ratio(enzyme_df, "sequence"),
    }

    report["cross_table"] = {
        "reaction_enzyme_missing_in_enzyme_table": int(len(reaction_ids - enzyme_ids)),
        "site_enzyme_missing_in_enzyme_table": int(len(site_ids - enzyme_ids)),
        "site_enzyme_missing_in_reaction_table": int(len(site_ids - reaction_ids)),
    }

    gate_failures = []
    if report["schema"]["enzyme_missing"]:
        gate_failures.append("enzyme schema missing required columns")
    if report["schema"]["reaction_missing"]:
        gate_failures.append("reaction schema missing required columns")
    if report["schema"]["site_missing"]:
        gate_failures.append("site schema missing required columns")
    if report["quality"]["site_true_site_in_candidate_ratio"] < 0.95:
        gate_failures.append("site_true_site_in_candidate_ratio < 0.95")
    if report["quality"]["reaction_unresolved_smiles_ratio"] > 0.2:
        gate_failures.append("reaction_unresolved_smiles_ratio > 0.20")
    if report["cross_table"]["site_enzyme_missing_in_enzyme_table"] > 0:
        gate_failures.append("site has enzyme ids missing in enzyme table")

    report["qa_gate"] = {
        "pass": len(gate_failures) == 0,
        "failures": gate_failures,
    }

    out_path = root / args.out
    out_path.write_text(json.dumps(report, ensure_ascii=True, indent=2), encoding="utf-8")

    print(f"Wrote: {out_path}")
    print(f"QA PASS: {report['qa_gate']['pass']}")
    if gate_failures:
        print("Failures:")
        for f in gate_failures:
            print(f"- {f}")


if __name__ == "__main__":
    main()
