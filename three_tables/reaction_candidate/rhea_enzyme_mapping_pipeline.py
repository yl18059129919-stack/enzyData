#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
from typing import Any, Dict, List

import pandas as pd


# =========================
# Config
# =========================
INPUT_REACTION_FILE = "reaction_linkage_pre.csv"
FALLBACK_REACTION_FILE = "reaction_linkage_pre_rhea.csv"
RHEA_DIRECTIONS_FILE = "rhea-directions.tsv"
RHEA2EC_FILE = "rhea2ec.tsv"
RHEA2UNIPROT_FILE = "rhea2uniprot.tsv"
OUTPUT_FILE = "reaction_linkage_enriched.csv"


# =========================
# Helpers
# =========================
def _info(msg: str) -> None:
    print(f"[info] {msg}")


def _warn(msg: str) -> None:
    print(f"[warning] {msg}")


def _ensure_file_exists(path: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(f"File not found: {path}")


def _pick_existing_path(primary: str, alternates: List[str]) -> str:
    candidates = [primary] + alternates
    for p in candidates:
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"None of candidate files exist: {candidates}")


def _normalize_colnames(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).strip() for c in out.columns]
    return out


def _split_semicolon_values(v: Any) -> List[str]:
    s = "" if v is None else str(v).strip()
    if not s:
        return []
    return [x.strip() for x in s.split(";") if x.strip()]


def _dedup_sorted(values: List[str]) -> List[str]:
    return sorted(set([x for x in values if x]))


# =========================
# Required functions
# =========================
def load_input() -> pd.DataFrame:
    input_path = _pick_existing_path(INPUT_REACTION_FILE, [FALLBACK_REACTION_FILE])
    df = pd.read_csv(input_path, dtype=str, keep_default_na=False)
    df = _normalize_colnames(df)

    if df.shape[0] == 0 and input_path != FALLBACK_REACTION_FILE and os.path.exists(FALLBACK_REACTION_FILE):
        _warn(
            f"Input '{INPUT_REACTION_FILE}' has 0 rows, fallback to '{FALLBACK_REACTION_FILE}'"
        )
        input_path = FALLBACK_REACTION_FILE
        df = pd.read_csv(FALLBACK_REACTION_FILE, dtype=str, keep_default_na=False)
        df = _normalize_colnames(df)

    required_min = [
        "reaction_link_id",
        "reaction",
        "substrate_smiles",
        "product_smiles",
        "link_key",
        "pair_status",
    ]

    for col in required_min:
        if col not in df.columns:
            _warn(f"Missing input column '{col}', filled with empty string")
            df[col] = ""

    _info(f"load_input source: {input_path}")
    _info(f"load_input shape: {df.shape}")
    return df


def extract_rhea_id(reaction_link_id: str) -> str:
    s = "" if reaction_link_id is None else str(reaction_link_id).strip()
    if not s:
        return ""
    return s.split("_", 1)[0].strip()


def load_rhea_directions() -> pd.DataFrame:
    map_path = _pick_existing_path(
        RHEA_DIRECTIONS_FILE,
        [
            os.path.join("Downloads", "rhea-directions.tsv"),
            os.path.join(os.path.expanduser("~"), "Downloads", "rhea-directions.tsv"),
        ],
    )

    # Use sep=None to tolerate tabs or variable whitespace.
    df = pd.read_csv(map_path, sep=None, engine="python", dtype=str, keep_default_na=False)
    df = _normalize_colnames(df)

    upper_map = {c.upper(): c for c in df.columns}
    master_col = None
    for candidate in ["RHEA_ID_MASTER", "MASTER_ID"]:
        if candidate in upper_map:
            master_col = upper_map[candidate]
            break
    if master_col is None:
        raise RuntimeError("rhea-directions.tsv must contain master id column")

    direction_cols = [c for c in df.columns if c != master_col and str(c).upper().startswith("RHEA_ID")]
    if not direction_cols:
        raise RuntimeError("rhea-directions.tsv must contain direction id columns")

    rows: List[Dict[str, str]] = []
    for _, row in df.iterrows():
        master_id = str(row.get(master_col, "")).strip()
        if not master_id:
            continue

        # Master ID should resolve to itself.
        rows.append({"direction_id": master_id, "master_id": master_id})

        for c in direction_cols:
            direction_id = str(row.get(c, "")).strip()
            if direction_id:
                rows.append({"direction_id": direction_id, "master_id": master_id})

    out = pd.DataFrame(rows)
    out = out.drop_duplicates()

    _info(f"load_rhea_directions source: {map_path}")
    _info(f"load_rhea_directions shape: {out.shape}")
    return out


def load_rhea2ec() -> pd.DataFrame:
    map_path = _pick_existing_path(
        RHEA2EC_FILE,
        [
            os.path.join("Downloads", "rhea2ec.tsv"),
            os.path.join(os.path.expanduser("~"), "Downloads", "rhea2ec.tsv"),
        ],
    )

    df = pd.read_csv(map_path, sep="\t", dtype=str, keep_default_na=False)
    df = _normalize_colnames(df)

    upper_map = {c.upper(): c for c in df.columns}
    master_col = None
    for candidate in ["MASTER_ID", "RHEA_ID_MASTER", "RHEA_ID"]:
        if candidate in upper_map:
            master_col = upper_map[candidate]
            break
    if master_col is None:
        raise RuntimeError("rhea2ec.tsv must contain one of: MASTER_ID, RHEA_ID_MASTER, RHEA_ID")

    ec_col = None
    for candidate in ["EC", "ID"]:
        if candidate in upper_map:
            ec_col = upper_map[candidate]
            break
    if ec_col is None:
        raise RuntimeError("rhea2ec.tsv must contain EC-like column: EC or ID")

    out = df[[master_col, ec_col]].copy()
    out.columns = ["master_id", "ecnumber"]
    out["master_id"] = out["master_id"].astype(str).str.strip()
    out["ecnumber"] = out["ecnumber"].astype(str).str.strip()
    out = out[(out["master_id"] != "") & (out["ecnumber"] != "")]
    out = out.drop_duplicates()

    _info(f"load_rhea2ec source: {map_path}")
    _info(f"load_rhea2ec shape: {out.shape}")
    return out


def load_rhea2uniprot() -> pd.DataFrame:
    map_path = _pick_existing_path(
        RHEA2UNIPROT_FILE,
        [
            "rhea2uniprot_sprot.tsv",
            os.path.join("Downloads", "rhea2uniprot_sprot.tsv"),
            os.path.join(os.path.expanduser("~"), "Downloads", "rhea2uniprot_sprot.tsv"),
        ],
    )

    df = pd.read_csv(map_path, sep="\t", dtype=str, keep_default_na=False)
    df = _normalize_colnames(df)

    upper_map = {c.upper(): c for c in df.columns}
    master_col = None
    for candidate in ["MASTER_ID", "RHEA_ID_MASTER", "RHEA_ID"]:
        if candidate in upper_map:
            master_col = upper_map[candidate]
            break
    if master_col is None:
        raise RuntimeError("rhea2uniprot.tsv must contain one of: MASTER_ID, RHEA_ID_MASTER, RHEA_ID")

    uniprot_col = None
    for candidate in ["UNIPROT", "ID"]:
        if candidate in upper_map:
            uniprot_col = upper_map[candidate]
            break
    if uniprot_col is None:
        raise RuntimeError("rhea2uniprot.tsv must contain UniProt-like column: UNIPROT or ID")

    out = df[[master_col, uniprot_col]].copy()
    out.columns = ["master_id", "uniprot_id"]
    out["master_id"] = out["master_id"].astype(str).str.strip()
    out["uniprot_id"] = out["uniprot_id"].astype(str).str.strip()
    out = out[(out["master_id"] != "") & (out["uniprot_id"] != "")]
    out = out.drop_duplicates()

    _info(f"load_rhea2uniprot source: {map_path}")
    _info(f"load_rhea2uniprot shape: {out.shape}")
    return out


def build_mapping(df_ec: pd.DataFrame, df_uniprot: pd.DataFrame) -> pd.DataFrame:
    ec_map = (
        df_ec.groupby("master_id", as_index=False)["ecnumber"]
        .agg(lambda x: ";".join(_dedup_sorted([str(v).strip() for v in x if str(v).strip()])))
    )

    uni_map = (
        df_uniprot.groupby("master_id", as_index=False)["uniprot_id"]
        .agg(lambda x: ";".join(_dedup_sorted([str(v).strip() for v in x if str(v).strip()])))
    )

    mapping = ec_map.merge(uni_map, on="master_id", how="outer")
    mapping["ecnumber"] = mapping["ecnumber"].fillna("")
    mapping["uniprot_id"] = mapping["uniprot_id"].fillna("")

    _info(f"build_mapping shape: {mapping.shape}")
    return mapping


def generate_enzyme_registry_id(uniprot_id: str, ecnumber: str) -> str:
    uni = "" if uniprot_id is None else str(uniprot_id).strip()
    ec = "" if ecnumber is None else str(ecnumber).strip()

    if uni:
        return uni
    if ec:
        return ec
    return "UNRESOLVED"


def merge_mapping(df_reaction: pd.DataFrame, direction_df: pd.DataFrame, mapping_df: pd.DataFrame) -> pd.DataFrame:
    out = df_reaction.copy()
    out["rhea_id"] = out["reaction_link_id"].apply(extract_rhea_id)
    out = out.rename(columns={"rhea_id": "direction_id"})

    out = out.merge(direction_df, on="direction_id", how="left")
    out["master_id"] = out["master_id"].fillna("")
    out["master_id"] = out.apply(
        lambda r: r.get("master_id", "").strip() if str(r.get("master_id", "")).strip() else str(r.get("direction_id", "")).strip(),
        axis=1,
    )

    out = out.merge(mapping_df, on="master_id", how="left")
    out["ecnumber"] = out["ecnumber"].fillna("")
    out["uniprot_id"] = out["uniprot_id"].fillna("")

    out["enzyme_registry_id"] = out.apply(
        lambda r: generate_enzyme_registry_id(r.get("uniprot_id", ""), r.get("ecnumber", "")),
        axis=1,
    )

    _info(f"merge_mapping shape: {out.shape}")
    return out


def validate_smiles(df: pd.DataFrame) -> pd.DataFrame:
    def is_valid_smiles(s: Any) -> bool:
        return isinstance(s, str) and ("*" not in s) and len(s) > 0

    out = df.copy()
    out["smiles_valid_status"] = out.apply(
        lambda r: "valid"
        if is_valid_smiles(r.get("substrate_smiles", "")) and is_valid_smiles(r.get("product_smiles", ""))
        else "invalid_smiles",
        axis=1,
    )

    _info(f"validate_smiles shape: {out.shape}")
    return out


def _print_stats(df: pd.DataFrame) -> None:
    total_rows = len(df)
    unique_rhea = df["direction_id"].nunique(dropna=True)
    unique_master = df["master_id"].nunique(dropna=True) if "master_id" in df.columns else 0
    enzyme_rows = (df["enzyme_registry_id"].astype(str).str.strip() != "UNRESOLVED").sum()
    unresolved_rows = (df["enzyme_registry_id"].astype(str).str.strip() == "UNRESOLVED").sum()
    valid_smiles_rows = (df["smiles_valid_status"] == "valid").sum()

    _info(f"Total rows: {total_rows}")
    _info(f"Unique direction_id: {unique_rhea}")
    _info(f"Unique master_id: {unique_master}")
    _info(f"Rows with enzyme: {int(enzyme_rows)}")
    _info(f"UNRESOLVED rows: {int(unresolved_rows)}")
    _info(f"valid_smiles rows: {int(valid_smiles_rows)}")

    # Optional diagnostics
    if "link_key" in df.columns:
        dup_link = int(df["link_key"].duplicated().sum())
        _info(f"Duplicate link_key rows: {dup_link}")

    if "ecnumber" in df.columns:
        ec_series = (
            df["ecnumber"].fillna("").astype(str).apply(_split_semicolon_values).explode().dropna()
        )
        ec_series = ec_series[ec_series.astype(str).str.strip() != ""]
        top_ec = ec_series.value_counts().head(10)
        _info("Top 10 EC distribution:")
        if len(top_ec) == 0:
            _info("  (empty)")
        else:
            for ec, cnt in top_ec.items():
                _info(f"  {ec}: {cnt}")


def main() -> None:
    _info("Start rhea_enzyme_mapping_pipeline")

    reaction_df = load_input()
    direction_df = load_rhea_directions()
    ec_df = load_rhea2ec()
    uniprot_df = load_rhea2uniprot()

    mapping_df = build_mapping(ec_df, uniprot_df)
    merged_df = merge_mapping(reaction_df, direction_df, mapping_df)
    final_df = validate_smiles(merged_df)

    final_df["source_file"] = "rhea-reaction-smiles.tsv"
    final_df["cross_source_completion_status"] = "rhea+ec+uniprot"
    final_df["evidence_note"] = "from_rhea_pipeline"

    output_columns = [
        "reaction_link_id",
        "direction_id",
        "master_id",
        "enzyme_registry_id",
        "ecnumber",
        "uniprot_id",
        "reaction",
        "substrate_smiles",
        "product_smiles",
        "link_key",
        "pair_status",
        "smiles_valid_status",
        "source_file",
        "cross_source_completion_status",
        "evidence_note",
    ]

    for col in output_columns:
        if col not in final_df.columns:
            final_df[col] = ""

    final_df = final_df[output_columns].copy()
    final_df = final_df.fillna("")

    _print_stats(final_df)

    final_df.to_csv(OUTPUT_FILE, index=False)
    _info(f"Output saved: {OUTPUT_FILE}")
    _info(f"Output shape: {final_df.shape}")
    _info("Done")


if __name__ == "__main__":
    main()
