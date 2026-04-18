#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import ast
import json
import os
import time
import urllib.parse
from typing import Any, Dict, List, Tuple

import pandas as pd
import requests
from rdkit import Chem


# =========================
# Config
# =========================
INPUT_FILE = r"C:\Users\YangLu\parsed_reactions_rhea.csv"
OUTPUT_FILE = r"C:\Users\YangLu\reaction_linkage_pre_rhea.csv"
SMILES_CACHE_FILE = r"C:\Users\YangLu\smiles_cache_rhea.json"
SLEEP_MS = 100
MAX_ROWS = 100000
PROGRESS_EVERY = 500
CACHE_SAVE_EVERY = 200


def info(msg: str) -> None:
    print(f"[info] {msg}")


def warning(msg: str) -> None:
    print(f"[warning] {msg}")


def load_cache(path: str) -> Dict[str, str]:
    if not os.path.exists(path):
        return {}
    try:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        if isinstance(data, dict):
            return {str(k): str(v) for k, v in data.items()}
    except Exception as exc:
        warning(f"Cache load failed, start empty cache: {exc}")
    return {}


def save_cache(path: str, cache: Dict[str, str]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(cache, f, ensure_ascii=False, indent=2)


def parse_list_field(x: Any) -> List[str]:
    if x is None:
        return []
    s = str(x).strip()
    if not s:
        return []

    # JSON list
    if s.startswith("[") and s.endswith("]"):
        try:
            val = json.loads(s)
            if isinstance(val, list):
                return [str(v).strip() for v in val if str(v).strip()]
        except json.JSONDecodeError:
            pass

        # Python literal fallback
        try:
            val = ast.literal_eval(s)
            if isinstance(val, list):
                return [str(v).strip() for v in val if str(v).strip()]
        except Exception:
            pass

    # Delimited forms
    if ";" in s:
        return [v.strip() for v in s.split(";") if v.strip()]
    if "," in s:
        return [v.strip() for v in s.split(",") if v.strip()]

    return [s]


def expand_pairs(substrates: List[str], products: List[str]) -> List[Tuple[str, str]]:
    out: List[Tuple[str, str]] = []
    for s in substrates:
        for p in products:
            out.append((s, p))
    return out


def resolve_smiles(name: str, cache: Dict[str, str], session: requests.Session) -> str:
    key = (name or "").strip()
    if not key:
        return ""

    # Shortcut: if token itself is a valid SMILES, use it directly.
    if is_valid_smiles(key):
        can = canonicalize_smiles(key)
        cache[key] = can or key
        return cache[key]

    if key in cache:
        return cache[key]

    encoded = urllib.parse.quote(key, safe="")
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{encoded}/property/CanonicalSMILES/JSON"
    )

    smiles = ""
    try:
        resp = session.get(url, timeout=30)
        if resp.status_code == 200:
            data = resp.json()
            props = data.get("PropertyTable", {}).get("Properties", [])
            if props and isinstance(props, list):
                smiles = str(props[0].get("CanonicalSMILES", "") or "").strip()
        elif resp.status_code != 404:
            warning(f"PubChem HTTP {resp.status_code} for {key}")
    except Exception as exc:
        warning(f"PubChem resolve failed for {key}: {exc}")

    cache[key] = smiles
    if SLEEP_MS > 0:
        time.sleep(SLEEP_MS / 1000.0)
    return smiles


def is_valid_smiles(smiles: str) -> bool:
    s = (smiles or "").strip()
    if not s:
        return False
    return Chem.MolFromSmiles(s) is not None


def canonicalize_smiles(smiles: str) -> str:
    s = (smiles or "").strip()
    if not s:
        return ""
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def main() -> None:
    if not os.path.exists(INPUT_FILE):
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    info(f"INPUT_FILE={INPUT_FILE}")
    info(f"OUTPUT_FILE={OUTPUT_FILE}")
    info(f"SMILES_CACHE_FILE={SMILES_CACHE_FILE}")

    df = pd.read_csv(INPUT_FILE, dtype=str, keep_default_na=False, nrows=MAX_ROWS)
    cache = load_cache(SMILES_CACHE_FILE)
    session = requests.Session()

    out_rows: List[Dict[str, str]] = []

    total = len(df)
    cache_updates = 0
    valid_count = 0
    missing_count = 0
    invalid_count = 0

    for i, row in enumerate(df.itertuples(index=False), start=1):
        try:
            r = row._asdict()
            source_dataset = str(r.get("source_dataset", "") or "").strip()
            reaction_id_raw = str(r.get("reaction_id_raw", "") or "").strip()
            reaction = str(r.get("reaction", "") or "").strip()

            substrates = parse_list_field(r.get("substrates", ""))
            products = parse_list_field(r.get("products", ""))
            pairs = expand_pairs(substrates, products)

            if not pairs:
                warning(f"Row {i}: no pairs generated")

            for j, (sub_name, prod_name) in enumerate(pairs, start=1):
                sub_smiles = resolve_smiles(sub_name, cache, session)
                prod_smiles = resolve_smiles(prod_name, cache, session)
                cache_updates += 2

                sub_can = canonicalize_smiles(sub_smiles) if sub_smiles else ""
                prod_can = canonicalize_smiles(prod_smiles) if prod_smiles else ""

                if not sub_smiles or not prod_smiles:
                    pair_status = "missing_smiles"
                    missing_count += 1
                elif not is_valid_smiles(sub_smiles) or not is_valid_smiles(prod_smiles):
                    pair_status = "invalid_smiles"
                    invalid_count += 1
                elif not sub_can or not prod_can:
                    pair_status = "invalid_smiles"
                    invalid_count += 1
                else:
                    pair_status = "valid_pair"
                    valid_count += 1

                link_key = f"{sub_can}>>{prod_can}" if sub_can and prod_can else ""
                reaction_link_id = f"{reaction_id_raw or 'row'+str(i)}_{j}"

                out_rows.append(
                    {
                        "reaction_link_id": reaction_link_id,
                        "enzyme_registry_id": "UNRESOLVED",
                        "source_dataset": source_dataset,
                        "reaction": reaction,
                        "substrate_name_raw": sub_name,
                        "product_name_raw": prod_name,
                        "substrate_smiles": sub_smiles,
                        "product_smiles": prod_smiles,
                        "link_key": link_key,
                        "pair_status": pair_status,
                    }
                )

                if cache_updates >= CACHE_SAVE_EVERY:
                    save_cache(SMILES_CACHE_FILE, cache)
                    cache_updates = 0

        except Exception as exc:
            warning(f"Row {i}: processing failed: {exc}")

        if i % PROGRESS_EVERY == 0 or i == total:
            info(f"Processed rows: {i}/{total}, pairs={len(out_rows)}")

    if cache_updates > 0:
        save_cache(SMILES_CACHE_FILE, cache)

    out_df = pd.DataFrame(
        out_rows,
        columns=[
            "reaction_link_id",
            "enzyme_registry_id",
            "source_dataset",
            "reaction",
            "substrate_name_raw",
            "product_name_raw",
            "substrate_smiles",
            "product_smiles",
            "link_key",
            "pair_status",
        ],
    )
    out_df.to_csv(OUTPUT_FILE, index=False, encoding="utf-8")

    info("Done")
    info(f"Output rows: {len(out_df)}")
    info(f"valid_pair={valid_count}")
    info(f"missing_smiles={missing_count}")
    info(f"invalid_smiles={invalid_count}")


if __name__ == "__main__":
    main()
