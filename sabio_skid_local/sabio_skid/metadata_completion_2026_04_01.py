import json
from collections import defaultdict
from pathlib import Path

import pandas as pd

BASE_V1 = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1")
BASE_DS = Path(r"C:\Users\YangLu\Desktop\data scraping")

CATALOG_PATH = BASE_V1 / "selectivity_moe_trainable_catalog.csv"
INPUT_TRIPLETS_PATH = BASE_DS / "selectivity_moe_trainable_catalog_new_triplets_2026-04-01.csv"
REGISTRY_PATH = BASE_DS / "enzyme_registry_final_updated.csv"
CANDIDATE_PATH = BASE_DS / "reaction_candidate_pool.csv"
LINKAGE_PATH = BASE_DS / "reaction_linkage_enriched.csv"
SITE_PATH = BASE_DS / "site_selectivity_samples.csv"
SKID_ROWS_PATH = BASE_DS / "skid_literature_completed_new_rows_2026-03-31.csv"

OUT_CSV = BASE_DS / "selectivity_moe_trainable_catalog_metadata_completed_2026-04-01.csv"
OUT_REPORT = BASE_DS / "metadata_completion_report_2026-04-01.json"


def s(x):
    if pd.isna(x):
        return ""
    return str(x).strip()


def non_empty(v):
    return s(v) != ""


def to_key3(a, b, c):
    return (s(a), s(b), s(c))


catalog = pd.read_csv(CATALOG_PATH, low_memory=False)
triplets = pd.read_csv(INPUT_TRIPLETS_PATH, low_memory=False)
registry = pd.read_csv(REGISTRY_PATH, low_memory=False)
candidate = pd.read_csv(CANDIDATE_PATH, low_memory=False)
linkage = pd.read_csv(LINKAGE_PATH, low_memory=False)
site = pd.read_csv(SITE_PATH, low_memory=False)
skid = pd.read_csv(SKID_ROWS_PATH, low_memory=False)

schema_cols = list(catalog.columns)

# Build registry indexes.
registry["enzyme_registry_id"] = registry["enzyme_registry_id"].astype(str).str.strip()
reg_by_enzyme = {rid: row for rid, row in registry.set_index("enzyme_registry_id").iterrows()}
reg_by_uniprot = {}
for _, rr in registry.iterrows():
    up = s(rr.get("uniprot_primary"))
    if up:
        reg_by_uniprot[up] = rr

# Build strict reaction+enzyme closure index from linkage.
reaction_enzyme_pairs = set()
reaction_to_linkage_reaction = {}
for _, r in linkage.iterrows():
    enz = s(r.get("enzyme_registry_id"))
    if not enz:
        continue
    rid_candidates = [s(r.get("direction_id")), s(r.get("master_id"))]
    rl = s(r.get("reaction_link_id"))
    if "_" in rl:
        rid_candidates.append(rl.split("_")[0])
    for rid in rid_candidates:
        if rid:
            reaction_enzyme_pairs.add((rid, enz))
            if rid not in reaction_to_linkage_reaction and non_empty(r.get("reaction")):
                reaction_to_linkage_reaction[rid] = s(r.get("reaction"))

# Build reaction_id -> reaction string from candidate pool.
reaction_to_candidate_reaction = {}
for _, r in candidate.iterrows():
    rid = s(r.get("reaction_id"))
    if rid and rid not in reaction_to_candidate_reaction:
        reaction_to_candidate_reaction[rid] = s(r.get("reaction_key"))

# Site indexes (strict exact keys).
site_by_enzyme_triplet = {}
site_by_uniprot_triplet = {}
for _, r in site.iterrows():
    enz = s(r.get("enzyme_registry_id"))
    key3 = to_key3(r.get("substrate_smiles"), r.get("product_smiles"), "")
    if enz and non_empty(key3[0]) and non_empty(key3[1]):
        site_by_enzyme_triplet[(enz, key3[0], key3[1])] = {
            "candidate_sites": s(r.get("candidate_sites")),
            "true_site": s(r.get("true_site")),
            "n_candidates": s(r.get("n_candidates")),
        }
    up = s(r.get("uniprot_primary"))
    if up and non_empty(key3[0]) and non_empty(key3[1]):
        site_by_uniprot_triplet[(up, key3[0], key3[1])] = {
            "candidate_sites": s(r.get("candidate_sites")),
            "true_site": s(r.get("true_site")),
            "n_candidates": s(r.get("n_candidates")),
        }

# SKiD fallback for site/reaction fields by exact triplet + uniprot.
skid_site_by_triplet_up = {}
skid_reaction_by_rid = {}
for _, r in skid.iterrows():
    rid = s(r.get("reaction_id_raw"))
    if rid and rid not in skid_reaction_by_rid and non_empty(r.get("reaction")):
        skid_reaction_by_rid[rid] = s(r.get("reaction"))
    up = s(r.get("uniprot_primary"))
    sub = s(r.get("substrate_smiles"))
    prod = s(r.get("product_smiles"))
    if up and sub and prod:
        skid_site_by_triplet_up[(up, sub, prod)] = {
            "candidate_sites": s(r.get("candidate_sites")),
            "true_site": s(r.get("true_site")),
            "n_candidates": s(r.get("n_candidates")),
        }

# Report counters.
report = {
    "total_input_rows": int(len(triplets)),
    "metadata_completed": 0,
    "dropped_no_reaction_id": 0,
    "dropped_no_sequence_match": 0,
    "filled_fields": {
        "candidate_sites": 0,
        "true_site": 0,
        "uniprot_primary": 0,
        "reaction": 0,
    },
}

out_rows = []
seen_triplets = set()

for _, row in triplets.iterrows():
    sub = s(row.get("substrate_smiles"))
    prod = s(row.get("product_smiles"))
    seq = s(row.get("resolved_sequence"))

    if not (sub and prod and seq):
        continue

    rid = s(row.get("reaction_id_raw"))
    if not rid:
        report["dropped_no_reaction_id"] += 1
        continue

    enzyme_id = s(row.get("enzyme")) or s(row.get("enzyme_proxy"))
    if not enzyme_id:
        report["dropped_no_sequence_match"] += 1
        continue

    # Strong closure check: same reaction_id + same enzyme_registry_id must exist.
    if (rid, enzyme_id) not in reaction_enzyme_pairs:
        report["dropped_no_reaction_id"] += 1
        continue

    reg_row = reg_by_enzyme.get(enzyme_id)
    if reg_row is None:
        report["dropped_no_sequence_match"] += 1
        continue

    reg_seq = s(reg_row.get("sequence"))
    reg_up = s(reg_row.get("uniprot_primary"))

    # Sequence-uniprot consistency must hold with registry record.
    if not reg_seq or seq != reg_seq:
        # allow direct uniprot mapping only if it still resolves to same sequence
        row_up = s(row.get("uniprot_primary")) or s(row.get("resolved_uniprot"))
        reg2 = reg_by_uniprot.get(row_up) if row_up else None
        if reg2 is None or s(reg2.get("sequence")) != seq or s(reg2.get("enzyme_registry_id")) != enzyme_id:
            report["dropped_no_sequence_match"] += 1
            continue
        reg_row = reg2
        reg_up = s(reg_row.get("uniprot_primary"))

    out = {c: ("" if c not in row else row[c]) for c in schema_cols}

    # Keep triplet unchanged.
    out["substrate_smiles"] = sub
    out["product_smiles"] = prod
    out["resolved_sequence"] = seq

    # Fill enzyme (only from enzyme_name column if it exists, otherwise keep original as required).
    if "enzyme_name" in registry.columns and non_empty(reg_row.get("enzyme_name")):
        if not non_empty(out.get("enzyme")):
            out["enzyme"] = s(reg_row.get("enzyme_name"))
    # Keep enzyme_registry_id key in enzyme_proxy for strict traceability.
    out["enzyme_proxy"] = enzyme_id

    # Fill uniprot_primary from registry with consistency.
    if not non_empty(out.get("uniprot_primary")) and reg_up:
        report["filled_fields"]["uniprot_primary"] += 1
    out["uniprot_primary"] = reg_up
    out["resolved_uniprot"] = reg_up

    # sequence_source fixed rule.
    out["sequence_source"] = "registry"
    out["resolved_sequence_source"] = "registry"

    # structure_index from registry when available.
    if non_empty(reg_row.get("structure_index")):
        out["structure_index"] = reg_row.get("structure_index")

    # reaction and reaction_id_raw from local sources by strict reaction_id.
    reaction_val = ""
    if rid in reaction_to_candidate_reaction and non_empty(reaction_to_candidate_reaction[rid]):
        reaction_val = reaction_to_candidate_reaction[rid]
    elif rid in reaction_to_linkage_reaction and non_empty(reaction_to_linkage_reaction[rid]):
        reaction_val = reaction_to_linkage_reaction[rid]
    elif rid in skid_reaction_by_rid and non_empty(skid_reaction_by_rid[rid]):
        reaction_val = skid_reaction_by_rid[rid]
    else:
        reaction_val = s(out.get("reaction"))

    if not non_empty(out.get("reaction")) and non_empty(reaction_val):
        report["filled_fields"]["reaction"] += 1
    out["reaction"] = reaction_val
    out["reaction_id_raw"] = rid

    # Site fields only from site_selectivity or SKiD exact keys.
    site_info = site_by_enzyme_triplet.get((enzyme_id, sub, prod))
    if site_info is None and reg_up:
        site_info = site_by_uniprot_triplet.get((reg_up, sub, prod))
    if site_info is None and reg_up:
        site_info = skid_site_by_triplet_up.get((reg_up, sub, prod))

    for fld in ["candidate_sites", "true_site", "n_candidates"]:
        if site_info and non_empty(site_info.get(fld)):
            if not non_empty(out.get(fld)):
                if fld in report["filled_fields"]:
                    report["filled_fields"][fld] += 1
            out[fld] = site_info.get(fld)

    # quality_score fixed rule.
    has_site = non_empty(out.get("candidate_sites")) or non_empty(out.get("true_site")) or non_empty(out.get("n_candidates"))
    if has_site:
        out["quality_score"] = 1.0
    else:
        # Expansion-derived rows are weaker certainty than strict closed-loop.
        if s(out.get("source_role")) == "enzyme_product_expansion":
            out["quality_score"] = 0.7
        else:
            out["quality_score"] = 0.9

    # Final required consistency check.
    if s(out.get("uniprot_primary")) != reg_up:
        report["dropped_no_sequence_match"] += 1
        continue

    dedup_key = (sub, seq, prod)
    if dedup_key in seen_triplets:
        continue
    seen_triplets.add(dedup_key)

    out_rows.append(out)

# Final schema-aligned output.
out_df = pd.DataFrame(out_rows, columns=schema_cols)
report["metadata_completed"] = int(len(out_df))

out_df.to_csv(OUT_CSV, index=False)
with open(OUT_REPORT, "w", encoding="utf-8") as f:
    json.dump(report, f, ensure_ascii=False, indent=2)

print(json.dumps(report, ensure_ascii=False, indent=2))
print(str(OUT_CSV))
print(str(OUT_REPORT))
