import json
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote

import pandas as pd
import requests
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

BASE_V1 = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1")
BASE_DS = Path(r"C:\Users\YangLu\Desktop\data scraping")

CATALOG_PATH = BASE_V1 / "selectivity_moe_trainable_catalog.csv"
EXISTING_EXPANDED_PATH = BASE_DS / "selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-03-31.csv"

REG_PATH = BASE_DS / "enzyme_registry_final_updated.csv"
CAND_PATH = BASE_DS / "reaction_candidate_pool.csv"
LINK_PATH = BASE_DS / "reaction_linkage_enriched.csv"

OUT_NEW_ROWS = BASE_DS / "selectivity_moe_trainable_catalog_new_triplets_2026-04-01.csv"
OUT_MERGED = BASE_DS / "selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-04-01.csv"
OUT_REPORT_JSON = BASE_DS / "triplet_expansion_report_2026-04-01.json"

# Controlled lookup budget for name-only substrates.
PUBCHEM_QUERY_LIMIT = 3000

COFACTOR_NAMES = {
    "nadh", "nad+", "nad", "nadph", "nadp+", "nadp",
    "atp", "adp", "amp",
    "o2", "oxygen", "h2o", "water", "h+", "proton", "phosphate",
    "pi", "ppi", "coa", "coenzyme a", "co-a", "coenzymea", "coa-sh",
}
COFACTOR_SMILES = {"O", "[H+]", "[H][H]", "O=O", "O=C=O"}

name_cache = {}
pubchem_query_count = 0
session = requests.Session()
session.trust_env = False

stats = {
    "new_triplets_added": 0,
    "from_strict_closed_loop": 0,
    "from_enzyme_product_expansion": 0,
    "filters": {
        "invalid_smiles": 0,
        "cofactor_filtered": 0,
        "deduplicated": 0,
        "missing_sequence": 0,
    },
    "valid_reaction_with_sequence": 0,
    "reaction_missing_sequence": 0,
    "reaction_missing_product": 0,
}


def safe_str(x):
    if pd.isna(x):
        return ""
    return str(x).strip()


def split_compounds(value):
    text = safe_str(value)
    if not text:
        return []
    if ";" in text or "|" in text:
        parts = re.split(r"[;|]", text)
    else:
        parts = [text]
    out = []
    for p in parts:
        p = p.strip()
        if not p:
            continue
        if ", " in p:
            out.extend([q.strip() for q in p.split(", ") if q.strip()])
        else:
            out.append(p)
    return out


def canonicalize_smiles(smiles):
    s = safe_str(smiles)
    if not s:
        return None
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True)


def resolve_name_to_smiles(name):
    global pubchem_query_count
    n = safe_str(name)
    if not n:
        return None
    key = n.lower()
    if key in name_cache:
        return name_cache[key]
    if pubchem_query_count >= PUBCHEM_QUERY_LIMIT:
        name_cache[key] = None
        return None
    if len(n) > 120 or "*" in n or not re.search(r"[A-Za-z]", n):
        name_cache[key] = None
        return None
    try:
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(n)}/property/CanonicalSMILES/JSON"
        pubchem_query_count += 1
        r = session.get(url, timeout=(2, 4))
        if r.status_code == 200:
            js = r.json()
            props = js.get("PropertyTable", {}).get("Properties", [])
            if props:
                can = canonicalize_smiles(props[0].get("CanonicalSMILES"))
                name_cache[key] = can
                return can
    except BaseException:
        pass
    name_cache[key] = None
    return None


def is_cofactor(raw_token, canonical_smiles_value):
    t = safe_str(raw_token).lower().replace(" ", "")
    if t in {c.replace(" ", "") for c in COFACTOR_NAMES}:
        return True
    if any(k in t for k in ["coenzymea", "nadph", "nadh", "nadp", "atp", "adp", "amp"]):
        return True
    if canonical_smiles_value in COFACTOR_SMILES:
        return True
    return False


def normalize_compound(smiles_value, name_value, allow_name_lookup=False):
    raw = safe_str(smiles_value) or safe_str(name_value)
    if not raw:
        return None
    can = canonicalize_smiles(raw)
    if can is None and allow_name_lookup and not safe_str(smiles_value):
        can = resolve_name_to_smiles(raw)
    if not can:
        stats["filters"]["invalid_smiles"] += 1
        return None
    if is_cofactor(raw, can):
        stats["filters"]["cofactor_filtered"] += 1
        return None
    return can


def parse_ec_levels(ec):
    e = safe_str(ec)
    if not e:
        return "", ""
    ps = e.split(".")
    return (".".join(ps[:3]) if len(ps) >= 3 else "", e)


catalog = pd.read_csv(CATALOG_PATH, low_memory=False)
existing_expanded = pd.read_csv(EXISTING_EXPANDED_PATH, low_memory=False)
registry = pd.read_csv(REG_PATH, low_memory=False)
cand = pd.read_csv(CAND_PATH, low_memory=False)
link = pd.read_csv(LINK_PATH, low_memory=False)

schema_cols = list(catalog.columns)

registry["enzyme_registry_id"] = registry["enzyme_registry_id"].astype(str).str.strip()
reg_map = {rid: row for rid, row in registry.set_index("enzyme_registry_id").iterrows()}

uniprot_to_sequence = {}
for _, rr in registry.iterrows():
    seq = safe_str(rr.get("sequence"))
    if not seq:
        continue
    up1 = safe_str(rr.get("uniprot_primary"))
    if up1 and up1 not in uniprot_to_sequence:
        uniprot_to_sequence[up1] = seq
    for up in split_compounds(rr.get("uniprot_all")):
        if up and up not in uniprot_to_sequence:
            uniprot_to_sequence[up] = seq


def resolve_sequence_for_enzyme(reg_row):
    seq = safe_str(reg_row.get("sequence"))
    if seq:
        return seq, safe_str(reg_row.get("sequence_source")) or "enzyme_registry"
    up = safe_str(reg_row.get("uniprot_primary"))
    if up and up in uniprot_to_sequence:
        return uniprot_to_sequence[up], "registry_uniprot_direct"
    for up2 in split_compounds(reg_row.get("uniprot_all")):
        if up2 in uniprot_to_sequence:
            return uniprot_to_sequence[up2], "registry_uniprot_direct"
    return "", ""


reaction_to_enz = defaultdict(set)
reaction_enzyme_to_substrates = defaultdict(set)
for _, r in link.iterrows():
    enz = safe_str(r.get("enzyme_registry_id"))
    if not enz:
        continue
    link_sub = normalize_compound(r.get("substrate_smiles"), "")
    for key in [safe_str(r.get("direction_id")), safe_str(r.get("master_id"))]:
        if key:
            reaction_to_enz[key].add(enz)
            if link_sub:
                reaction_enzyme_to_substrates[(key, enz)].add(link_sub)
    rlid = safe_str(r.get("reaction_link_id"))
    if "_" in rlid:
        key = rlid.split("_")[0]
        reaction_to_enz[key].add(enz)
        if link_sub:
            reaction_enzyme_to_substrates[(key, enz)].add(link_sub)

existing_triplets = set()
for df in [catalog, existing_expanded]:
    for _, r in df.iterrows():
        s = safe_str(r.get("substrate_smiles"))
        p = safe_str(r.get("product_smiles"))
        seq = safe_str(r.get("resolved_sequence"))
        if s and p and seq:
            existing_triplets.add((s, seq, p))

seen_new = set()
new_rows = []
entry_counter = 1


def add_triplet_row(source_role, substrate_smi, product_smi, reg_row, reaction_text, reaction_id_raw, ecnumber, cross_status):
    global entry_counter
    seq, seq_source = resolve_sequence_for_enzyme(reg_row)
    if not seq:
        stats["filters"]["missing_sequence"] += 1
        return False
    if substrate_smi == product_smi:
        stats["filters"]["invalid_smiles"] += 1
        return False

    key = (substrate_smi, seq, product_smi)
    if key in existing_triplets or key in seen_new:
        stats["filters"]["deduplicated"] += 1
        return False

    ec = safe_str(ecnumber) or safe_str(reg_row.get("ecnumber_raw"))
    ec3, ec4 = parse_ec_levels(ec)

    row = {c: "" for c in schema_cols}
    row.update({
        "supervision_tier": "silver",
        "source_origin": "data_scraping",
        "source_dataset": "reaction_candidate_pool",
        "source_role": source_role,
        "has_sequence": 1,
        "ecnumber": ec,
        "ec_level3": ec3,
        "ec_level4": ec4,
        "substrate_smiles": substrate_smi,
        "product_smiles": product_smi,
        "candidate_sites": "",
        "true_site": "",
        "n_candidates": "",
        "enzyme": safe_str(reg_row.get("enzyme_registry_id")),
        "reaction": safe_str(reaction_text),
        "uniprot_primary": safe_str(reg_row.get("uniprot_primary")),
        "sequence_source": seq_source,
        "structure_index": reg_row.get("structure_index", ""),
        "reaction_id_raw": safe_str(reaction_id_raw),
        "quality_score": "",
        "quality_bucket": "",
        "quality_subtier": "",
        "entry_id": f"exp_20260401_{entry_counter}",
        "uniprot_all": safe_str(reg_row.get("uniprot_all")),
        "enzyme_proxy": safe_str(reg_row.get("enzyme_proxy")) or safe_str(reg_row.get("enzyme_registry_id")),
        "link_key": f"{substrate_smi}>>{product_smi}",
        "protein_link_status": safe_str(reg_row.get("protein_link_status")),
        "resolved_sequence": seq,
        "resolved_sequence_source": seq_source,
        "resolved_uniprot": safe_str(reg_row.get("uniprot_primary")),
        "cross_source_completion_status": safe_str(cross_status),
    })

    new_rows.append(row)
    seen_new.add(key)
    entry_counter += 1
    return True


# Step 1: Build enzyme+substrate -> products map from known complete reactions.
enzyme_substrate_to_products = defaultdict(set)

# From linkage (direct, high-confidence)
for _, r in link.iterrows():
    enz = safe_str(r.get("enzyme_registry_id"))
    if not enz:
        continue
    sub = normalize_compound(r.get("substrate_smiles"), "", allow_name_lookup=False)
    prod = normalize_compound(r.get("product_smiles"), "", allow_name_lookup=False)
    if not sub or not prod:
        continue
    if sub == prod:
        stats["filters"]["invalid_smiles"] += 1
        continue
    enzyme_substrate_to_products[(enz, sub)].add(prod)

# From candidate_pool rows that already have product, mapped by reaction_id -> enzyme_registry_id
for _, r in cand.iterrows():
    rid = safe_str(r.get("reaction_id"))
    enzyme_ids = sorted(reaction_to_enz.get(rid, []))
    if not enzyme_ids:
        continue

    sub_tokens = split_compounds(r.get("substrate_smiles")) or split_compounds(r.get("substrate_name"))
    prod_tokens = split_compounds(r.get("product_smiles")) or split_compounds(r.get("product_name"))
    if not sub_tokens or not prod_tokens:
        continue

    for s in sub_tokens:
        sub = normalize_compound(s, "", allow_name_lookup=False) if safe_str(r.get("substrate_smiles")) else normalize_compound("", s, allow_name_lookup=False)
        if not sub:
            continue
        for p in prod_tokens:
            prod = normalize_compound(p, "", allow_name_lookup=False) if safe_str(r.get("product_smiles")) else normalize_compound("", p, allow_name_lookup=False)
            if not prod:
                continue
            if sub == prod:
                stats["filters"]["invalid_smiles"] += 1
                continue
            for enz in enzyme_ids:
                enzyme_substrate_to_products[(enz, sub)].add(prod)


# Build output from strict closed-loop and enzyme-product expansion.
for _, r in cand.iterrows():
    rid = safe_str(r.get("reaction_id"))
    enzyme_ids = sorted(reaction_to_enz.get(rid, []))
    if not enzyme_ids:
        continue

    sub_tokens = split_compounds(r.get("substrate_smiles")) or split_compounds(r.get("substrate_name"))
    prod_tokens = split_compounds(r.get("product_smiles")) or split_compounds(r.get("product_name"))
    if not sub_tokens:
        continue

    # Reaction-level sequence availability stats on closed-loop pairs.
    valid_enz = []
    for enz in enzyme_ids:
        reg_row = reg_map.get(enz)
        if reg_row is None:
            stats["reaction_missing_sequence"] += 1
            continue
        seq, _ = resolve_sequence_for_enzyme(reg_row)
        if seq:
            valid_enz.append((enz, reg_row))
            stats["valid_reaction_with_sequence"] += 1
        else:
            stats["reaction_missing_sequence"] += 1

    if not valid_enz:
        continue

    # Canonical substrate list from candidate row.
    sub_cans = []
    has_sub_smiles = bool(safe_str(r.get("substrate_smiles")))
    for s in sub_tokens:
        sub = normalize_compound(
            s if has_sub_smiles else "",
            "" if has_sub_smiles else s,
            allow_name_lookup=(not has_sub_smiles),
        )
        if sub:
            sub_cans.append(sub)

    # Strict fallback: same reaction_id + same enzyme_registry_id from linkage substrate_smiles.
    enz_to_subs = {}
    for enz, _ in valid_enz:
        own_subs = set(sub_cans)
        if not own_subs:
            own_subs = set(reaction_enzyme_to_substrates.get((rid, enz), set()))
        if own_subs:
            enz_to_subs[enz] = own_subs

    if not enz_to_subs:
        continue

    # Strict closed-loop only when at least one valid canonical product is present.
    has_prod_smiles = bool(safe_str(r.get("product_smiles")))
    prod_cans = []
    for p in prod_tokens:
        prod = normalize_compound(
            p if has_prod_smiles else "",
            "" if has_prod_smiles else p,
            allow_name_lookup=False,
        )
        if prod:
            prod_cans.append(prod)

    if prod_cans:
        for enz, reg_row in valid_enz:
            for sub in sorted(enz_to_subs.get(enz, set())):
                for prod in prod_cans:
                    ok = add_triplet_row(
                        source_role="closed_loop_reaction_enzyme",
                        substrate_smi=sub,
                        product_smi=prod,
                        reg_row=reg_row,
                        reaction_text=r.get("reaction_key", ""),
                        reaction_id_raw=rid,
                        ecnumber=r.get("ec_number", ""),
                        cross_status="candidate_pool+linkage",
                    )
                    if ok:
                        stats["from_strict_closed_loop"] += 1
    else:
        # Missing/invalid product: expand from same enzyme + same substrate known products.
        stats["reaction_missing_product"] += len(valid_enz)
        for enz, reg_row in valid_enz:
            for sub in sorted(enz_to_subs.get(enz, set())):
                for prod in sorted(enzyme_substrate_to_products.get((enz, sub), set())):
                    ok = add_triplet_row(
                        source_role="enzyme_product_expansion",
                        substrate_smi=sub,
                        product_smi=prod,
                        reg_row=reg_row,
                        reaction_text=r.get("reaction_key", ""),
                        reaction_id_raw=rid,
                        ecnumber=r.get("ec_number", ""),
                        cross_status="candidate_pool+linkage+enzyme_product",
                    )
                    if ok:
                        stats["from_enzyme_product_expansion"] += 1

stats["new_triplets_added"] = len(new_rows)

new_df = pd.DataFrame(new_rows, columns=schema_cols)
new_df.to_csv(OUT_NEW_ROWS, index=False)

# Write report first so stats are never lost even if merged target is locked.
stats["outputs"] = {
    "new_rows_path": str(OUT_NEW_ROWS),
    "merged_path": str(OUT_MERGED),
    "report_path": str(OUT_REPORT_JSON),
}
with open(OUT_REPORT_JSON, "w", encoding="utf-8") as f:
    json.dump(stats, f, ensure_ascii=False, indent=2)

merged = pd.concat([existing_expanded, new_df], ignore_index=True)
try:
    merged.to_csv(OUT_MERGED, index=False)
except PermissionError:
    fallback = BASE_DS / "selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-04-01.strict.csv"
    merged.to_csv(fallback, index=False)
    stats["outputs"]["merged_path"] = str(fallback)
    with open(OUT_REPORT_JSON, "w", encoding="utf-8") as f:
        json.dump(stats, f, ensure_ascii=False, indent=2)

print(json.dumps(stats, ensure_ascii=False, indent=2))
