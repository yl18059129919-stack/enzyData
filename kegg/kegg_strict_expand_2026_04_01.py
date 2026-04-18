import argparse
import csv
import importlib
import json
import re
import time
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Set, Tuple

import pandas as pd
import requests
try:
    Chem = importlib.import_module("rdkit.Chem")
    RDLogger = importlib.import_module("rdkit.RDLogger")
    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except Exception:
    Chem = None
    HAS_RDKIT = False

DATE_TAG = "2026-04-01"

CATALOG_PATH = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\selectivity_moe_trainable_catalog.csv")
BASE_DS = Path(r"C:\Users\YangLu\Desktop\data scraping")
DEDUP_SABIO = BASE_DS / "sabio_skid_catalog_aligned_new_rows_2026-03-31.csv"
DEDUP_SKID = BASE_DS / "skid_literature_completed_new_rows_2026-03-31.csv"
EXISTING_EXPANDED = BASE_DS / "selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_2026-04-01.strict.csv"

OUT_CATALOG_WITH_KEGG = BASE_DS / f"selectivity_moe_trainable_catalog_expanded_sabio_skid_literature_{DATE_TAG}.strict.with_kegg.csv"

KEGG_SCAN_ROOTS = [
    Path(r"E:\enzyml_data\kegg"),
    Path(r"E:\enzyml_data\kegg_dump"),
]
PRIMARY_KEGG_ROOT = Path(r"E:\enzyml_data\kegg\kegg_dump")
COMPOUND_CACHE = PRIMARY_KEGG_ROOT / "tsv" / "cache" / "compound"
ENZYME_CACHE = PRIMARY_KEGG_ROOT / "tsv" / "cache" / "enzyme"

AUX_COMPOUND_NAME_TO_SMILES = Path(r"E:\enzyml_data\reme\dataset\compound_to_smiles.json")

OUT_TRIPLETS = BASE_DS / f"kegg_triplets_{DATE_TAG}.csv"
OUT_PAIRS = BASE_DS / f"kegg_pairs_missing_product_{DATE_TAG}.csv"
OUT_REPORT = BASE_DS / f"kegg_full_expansion_report_{DATE_TAG}.json"

CACHE_DIR = BASE_DS / "kegg_api_cache"
GENE_CACHE_JSON = CACHE_DIR / "kegg_gene_cache.json"
PUBCHEM_CACHE_JSON = CACHE_DIR / "pubchem_cid_smiles_cache.json"
UNIPROT_CACHE_JSON = CACHE_DIR / "uniprot_sequence_cache.json"

PUBCHEM_SLEEP_SEC = 0.2
UNIPROT_SLEEP_SEC = 0.2

COFACTOR_CIDS = {
    "C00001",  # H2O
    "C00002",  # ATP
    "C00003",  # NAD+
    "C00004",  # NADH
    "C00005",  # NADPH
    "C00006",  # NADP+
    "C00008",  # ADP
    "C00009",  # phosphate
    "C00013",  # diphosphate
    "C00020",  # AMP
    "C00080",  # H+
    "C00011",  # CO2
    "C00007",  # O2
    "C00010",  # CoA
}

COFACTOR_NAME_PATTERNS = [
    "nadh", "nadph", "nadp", "nad+", "nad", "atp", "adp", "amp",
    "water", "h2o", "oxygen", "o2", "phosphate", "coenzyme a", "coa",
]

AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
CID_RE = re.compile(r"C\d{5}")
EC_RE = re.compile(r"\d+\.\d+\.\d+\.\d+")
GENE_TOKEN_RE = re.compile(r"([A-Za-z0-9_\-]+):\s*(.+)")
UP_RE = re.compile(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9])\b")

session = requests.Session()
session.headers.update({"User-Agent": "kegg-strict-expander/1.0"})
session.trust_env = False

GENE_ENTRY_ENDPOINTS = [
    ("kegg_rest_api", "https://rest.kegg.jp/get/{gene_id}"),
    ("genome_rest_api", "https://rest.genome.jp/get/{gene_id}"),
]


def load_json(path: Path, default):
    if path.exists():
        with path.open("r", encoding="utf-8") as f:
            return json.load(f)
    return default


def save_json(path: Path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)


def canonicalize_smiles(smiles: str) -> str:
    raw = (smiles or "").strip()
    if not raw:
        return ""
    if not HAS_RDKIT:
        return raw
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol, canonical=True)


def parse_multiline_field(raw: str) -> str:
    return (raw or "").replace("||", " ").replace("\n", " ").strip()


def discover_reaction_tables() -> List[Path]:
    found: Set[Path] = set()
    for root in KEGG_SCAN_ROOTS:
        if not root.exists():
            continue
        for path in root.rglob("reaction.tsv"):
            if path.is_file():
                found.add(path)
    return sorted(found)


def iter_reaction_rows(paths: List[Path]) -> Iterator[dict]:
    for p in paths:
        with p.open("r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                row["__source_file"] = str(p)
                yield row


def parse_equation_cids(eq: str) -> Tuple[List[str], List[str]]:
    text = (eq or "").strip()
    if not text:
        return [], []
    if "<=>" in text:
        left, right = text.split("<=>", 1)
    elif "=>" in text:
        left, right = text.split("=>", 1)
    elif "=" in text:
        left, right = text.split("=", 1)
    else:
        return [], []
    return CID_RE.findall(left), CID_RE.findall(right)


def parse_ecs(raw_enzyme: str, raw_ec_list: str) -> List[str]:
    text = f"{raw_enzyme or ''} {raw_ec_list or ''}"
    ecs = sorted(set(EC_RE.findall(text)))
    return ecs


def parse_enzyme_genes_from_cache(ec: str) -> List[str]:
    p = ENZYME_CACHE / f"{ec}.txt"
    if not p.exists():
        return []
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    genes: List[str] = []
    in_genes = False
    for line in lines:
        if line.startswith("GENES"):
            in_genes = True
            payload = line.split("GENES", 1)[1].strip()
        elif in_genes and (line.startswith(" ") or line.startswith("\t")):
            payload = line.strip()
        else:
            if in_genes:
                break
            continue
        m = GENE_TOKEN_RE.match(payload)
        if not m:
            continue
        org = m.group(1)
        rest = m.group(2)
        for tok in rest.split():
            tok = tok.strip().rstrip(",;")
            if not tok:
                continue
            gene_id = tok.split("(")[0].strip()
            if gene_id:
                genes.append(f"{org}:{gene_id}")
    return sorted(set(genes))


def fetch_kegg_gene(gene_id: str, gene_cache: Dict[str, dict]) -> dict:
    if gene_id in gene_cache:
        cached = gene_cache[gene_id]
        if (cached.get("sequence") or "").strip():
            return cached

    out = {"sequence": "", "uniprot": "", "source": "gene_api_unavailable"}
    any_success = False

    for source_name, url_tpl in GENE_ENTRY_ENDPOINTS:
        url = url_tpl.format(gene_id=gene_id)
        try:
            r = session.get(url, timeout=(2, 5))
        except Exception:
            continue

        if r.status_code != 200 or not r.text:
            continue

        any_success = True
        txt = r.text
        lines = txt.splitlines()
        # Parse DBLINKS UniProt
        dblink = []
        in_dblink = False
        for ln in lines:
            if ln.startswith("DBLINKS"):
                in_dblink = True
                dblink.append(ln.split("DBLINKS", 1)[1].strip())
            elif in_dblink and ln.startswith(" "):
                dblink.append(ln.strip())
            elif in_dblink:
                break
        up = ""
        for d in dblink:
            if "UniProt" in d or "UniProtKB" in d:
                m = UP_RE.search(d)
                if m:
                    up = m.group(1)
                    break
        # Parse AASEQ
        seq = ""
        aa_start = None
        for i, ln in enumerate(lines):
            if ln.startswith("AASEQ"):
                aa_start = i + 1
                break
        if aa_start is not None:
            seq_lines = []
            for j in range(aa_start, len(lines)):
                ln = lines[j]
                if ln and not ln.startswith(" ") and re.match(r"^[A-Z_]+", ln):
                    break
                seq_lines.append(ln.strip())
            seq = "".join(seq_lines).replace(" ", "")
            if not AA_RE.match(seq):
                seq = ""

        out = {"sequence": seq, "uniprot": up, "source": source_name}
        break

    gene_cache[gene_id] = out
    return out


def fetch_uniprot_sequence(uniprot_id: str, uniprot_cache: Dict[str, str], cache_hits: Dict[str, int]) -> str:
    uid = (uniprot_id or "").strip()
    if not uid:
        return ""
    if uid in uniprot_cache:
        cache_hits["uniprot"] = cache_hits.get("uniprot", 0) + 1
        return (uniprot_cache.get(uid) or "").strip()

    seq = ""
    try:
        time.sleep(UNIPROT_SLEEP_SEC)
        url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
        r = session.get(url, timeout=(2, 5))
        if r.status_code == 200 and r.text:
            lines = [ln.strip() for ln in r.text.splitlines() if ln.strip() and not ln.startswith(">")]
            seq = "".join(lines)
            if not AA_RE.match(seq):
                seq = ""
    except Exception:
        seq = ""

    uniprot_cache[uid] = seq
    return seq


def parse_compound_cache(cid: str) -> dict:
    p = COMPOUND_CACHE / f"{cid}.txt"
    data = {"name": "", "pubchem_cid": ""}
    if not p.exists():
        return data
    txt = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    for i, ln in enumerate(txt):
        if ln.startswith("NAME") and not data["name"]:
            data["name"] = ln.split("NAME", 1)[1].strip().rstrip(";")
        if ln.startswith("DBLINKS") or ln.startswith(" "):
            if "PubChem:" in ln:
                part = ln.split("PubChem:", 1)[1].strip()
                m = re.search(r"\d+", part)
                if m:
                    data["pubchem_cid"] = m.group(0)
    return data


def fetch_pubchem_smiles(pubchem_cid: str, cid_cache: Dict[str, str]) -> str:
    if not pubchem_cid:
        return ""
    if pubchem_cid in cid_cache:
        return cid_cache[pubchem_cid]
    if cid_cache.get("__pubchem_api_down__"):
        return ""
    smi = ""
    try:
        time.sleep(PUBCHEM_SLEEP_SEC)
        u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{pubchem_cid}/property/CanonicalSMILES/JSON"
        r = session.get(u, timeout=(1, 3))
        if r.status_code == 200:
            js = r.json()
            props = js.get("PropertyTable", {}).get("Properties", [])
            if props:
                smi = props[0].get("CanonicalSMILES", "")
    except Exception:
        smi = ""
        cid_cache["__pubchem_api_down__"] = True
    cid_cache[pubchem_cid] = smi
    return smi


def resolve_compound_smiles(
    cid: str,
    name_to_smiles: Dict[str, object],
    pubchem_cache: Dict[str, str],
    cache_hits: Dict[str, int],
) -> Tuple[str, str]:
    cdat = parse_compound_cache(cid)

    if cdat.get("pubchem_cid"):
        from_cache = pubchem_cache.get(cdat["pubchem_cid"], "")
        if from_cache:
            cache_hits["pubchem"] = cache_hits.get("pubchem", 0) + 1
            can = canonicalize_smiles(from_cache)
            if can:
                return can, "pubchem_cache"

        raw_smi = fetch_pubchem_smiles(cdat["pubchem_cid"], pubchem_cache)
        if raw_smi:
            can = canonicalize_smiles(raw_smi)
            if can:
                return can, "pubchem_api"

    name = (cdat.get("name") or "").strip()
    if name:
        vals = name_to_smiles.get(name, [])
        if isinstance(vals, str):
            vals = [vals]
        if isinstance(vals, list) and vals:
            can = canonicalize_smiles(vals[0])
            if can:
                return can, "local_name_map"

    return "", ""


def is_cofactor(cid: str, name: str, smi: str) -> bool:
    if cid in COFACTOR_CIDS:
        return True
    low = (name or "").lower()
    for p in COFACTOR_NAME_PATTERNS:
        if p in low:
            return True
    if smi in {"O", "O=O", "[H+]"}:
        return True
    return False


def ec_levels(ec: str) -> Tuple[str, str]:
    parts = ec.split(".")
    return (".".join(parts[:3]) if len(parts) >= 3 else "", ec)


def load_catalog_schema() -> List[str]:
    schema_src = OUT_CATALOG_WITH_KEGG if OUT_CATALOG_WITH_KEGG.exists() else CATALOG_PATH
    df = pd.read_csv(schema_src, nrows=1)
    return list(df.columns)


def _read_existing_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, low_memory=False)


def load_existing_triplets() -> Set[Tuple[str, str, str]]:
    keys: Set[Tuple[str, str, str]] = set()
    for p in [OUT_TRIPLETS, OUT_CATALOG_WITH_KEGG]:
        if not p.exists():
            continue
        df = pd.read_csv(p, low_memory=False)
        for _, r in df.iterrows():
            s = str(r.get("substrate_smiles", "") or "").strip()
            e = str(r.get("resolved_sequence", "") or "").strip()
            pr = str(r.get("product_smiles", "") or "").strip()
            if s and e and pr:
                keys.add((s, e, pr))
    return keys


def load_existing_pairs() -> Set[Tuple[str, str]]:
    keys: Set[Tuple[str, str]] = set()
    for p in [OUT_PAIRS]:
        if not p.exists():
            continue
        df = pd.read_csv(p, low_memory=False)
        for _, r in df.iterrows():
            s = str(r.get("substrate_smiles", "") or "").strip()
            e = str(r.get("resolved_sequence", "") or "").strip()
            if s and e:
                keys.add((s, e))
    return keys


def load_existing_reaction_ids() -> Set[str]:
    ids: Set[str] = set()
    for p in [OUT_TRIPLETS, OUT_PAIRS]:
        if not p.exists():
            continue
        df = pd.read_csv(p, usecols=["reaction_id_raw"], low_memory=False)
        for x in df["reaction_id_raw"].astype(str).tolist():
            x = x.strip()
            if x and x.lower() != "nan":
                ids.add(x)
    return ids


def validate_schema_or_raise(path: Path, schema: List[str]):
    if not path.exists():
        return
    with path.open("r", encoding="utf-8", newline="") as f:
        header = next(csv.reader(f), [])
    if header != schema:
        raise ValueError(f"Schema mismatch for {path}. Expected exact catalog schema order.")


def append_rows(path: Path, rows: List[dict], schema: List[str]):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not path.exists()
    with path.open("a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=schema)
        if write_header:
            w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in schema})


def build(batch_size: Optional[int], max_genes_per_ec: int = 5, skip_known_reaction_ids: bool = True):
    schema = load_catalog_schema()
    validate_schema_or_raise(OUT_TRIPLETS, schema)
    validate_schema_or_raise(OUT_PAIRS, schema)
    validate_schema_or_raise(OUT_CATALOG_WITH_KEGG, schema)

    existing_triplet_set = load_existing_triplets()
    existing_pair_set = load_existing_pairs()
    existing_reaction_ids = load_existing_reaction_ids() if skip_known_reaction_ids else set()

    name_to_smiles = load_json(AUX_COMPOUND_NAME_TO_SMILES, {})
    gene_cache = load_json(GENE_CACHE_JSON, {})
    pubchem_cache = load_json(PUBCHEM_CACHE_JSON, {})
    uniprot_cache = load_json(UNIPROT_CACHE_JSON, {})

    reaction_tables = discover_reaction_tables()
    if not reaction_tables:
        raise FileNotFoundError("No reaction.tsv found under KEGG scan roots.")

    report = {
        "total_reactions_processed": 0,
        "new_triplets_added": 0,
        "new_pairs_added": 0,
        "filtered": {
            "missing_smiles": 0,
            "missing_sequence": 0,
            "cofactor_removed": 0,
            "ambiguous": 0,
            "deduplicated": 0,
        },
        "cache_hits": {
            "pubchem": 0,
            "uniprot": 0,
        },
        "reaction_sources": [str(p) for p in reaction_tables],
    }

    triplet_rows = []
    pair_rows = []
    seen_triplets = set()
    seen_pairs = set()
    seen_reaction_ids = set()

    for row in iter_reaction_rows(reaction_tables):
        if batch_size is not None and report["total_reactions_processed"] >= batch_size:
            break

        reaction_id = (row.get("ENTRY_ID") or "").strip() or (row.get("ENTRY") or "").strip().split()[-1]
        if not reaction_id:
            continue
        if reaction_id in seen_reaction_ids:
            continue
        seen_reaction_ids.add(reaction_id)

        if skip_known_reaction_ids and reaction_id in existing_reaction_ids:
            continue

        report["total_reactions_processed"] += 1

        equation = row.get("EQUATION", "")
        substrates, products = parse_equation_cids(equation)
        if not substrates:
            continue

        ecs = parse_ecs(row.get("ENZYME", ""), row.get("EC_LIST", ""))
        if not ecs:
            continue

        product_pool: List[Tuple[str, str, str]] = []
        for product_cid in sorted(set(products)):
            p_can, p_source = resolve_compound_smiles(product_cid, name_to_smiles, pubchem_cache, report["cache_hits"])
            p_name = parse_compound_cache(product_cid).get("name", "")
            if not p_can:
                report["filtered"]["missing_smiles"] += 1
                continue
            if is_cofactor(product_cid, p_name, p_can):
                report["filtered"]["cofactor_removed"] += 1
                continue
            product_pool.append((product_cid, p_can, p_source))

        if len(product_pool) > 1:
            report["filtered"]["ambiguous"] += 1
            continue

        ec_gene_records: List[Tuple[str, str, str, str]] = []
        seen_seq_within_reaction = set()
        for ec in ecs:
            genes = parse_enzyme_genes_from_cache(ec)
            if max_genes_per_ec > 0:
                genes = genes[:max_genes_per_ec]
            for g in genes:
                in_cache = g in gene_cache
                gdat = fetch_kegg_gene(g, gene_cache)
                seq = (gdat.get("sequence") or "").strip()
                up = (gdat.get("uniprot") or "").strip()
                seq_source = "gene_cache" if in_cache else (gdat.get("source") or "kegg_rest_api")

                if not seq and up:
                    up_seq = fetch_uniprot_sequence(up, uniprot_cache, report["cache_hits"])
                    if up_seq:
                        seq = up_seq
                        seq_source = "uniprot_api"

                if not seq:
                    report["filtered"]["missing_sequence"] += 1
                    continue

                seq_key = (ec, seq)
                if seq_key in seen_seq_within_reaction:
                    continue
                seen_seq_within_reaction.add(seq_key)
                ec_gene_records.append((ec, seq, up, seq_source))

        if not ec_gene_records:
            continue

        for scid in sorted(set(substrates)):
            s_can, s_source = resolve_compound_smiles(scid, name_to_smiles, pubchem_cache, report["cache_hits"])
            s_name = parse_compound_cache(scid).get("name", "")
            if not s_can:
                report["filtered"]["missing_smiles"] += 1
                continue
            if is_cofactor(scid, s_name, s_can):
                report["filtered"]["cofactor_removed"] += 1
                continue

            for ec, seq, up, seq_source in ec_gene_records:
                ec3, ec4 = ec_levels(ec)
                source_dataset = "kegg_dump_plus_external_api" if ("api" in s_source or "api" in seq_source) else "kegg_dump_local"

                if product_pool:
                    _, p_can, p_source = product_pool[0]
                    if s_can == p_can:
                        continue

                    key = (s_can, seq, p_can)
                    if key in existing_triplet_set or key in seen_triplets:
                        report["filtered"]["deduplicated"] += 1
                        continue

                    row_out = {c: "" for c in schema}
                    row_out.update({
                        "supervision_tier": "silver",
                        "source_origin": "kegg",
                        "source_dataset": "kegg_dump_plus_external_api" if ("api" in s_source or "api" in p_source or "api" in seq_source) else "kegg_dump_local",
                        "source_role": "kegg_triplet",
                        "has_sequence": True,
                        "ecnumber": ec,
                        "ec_level3": ec3,
                        "ec_level4": ec4,
                        "substrate_smiles": s_can,
                        "product_smiles": p_can,
                        "enzyme": "",
                        "reaction": reaction_id,
                        "reaction_id_raw": reaction_id,
                        "sequence_source": seq_source,
                        "resolved_sequence": seq,
                        "resolved_sequence_source": seq_source,
                        "resolved_uniprot": up,
                        "cross_source_completion_status": f"kegg_triplet_complete|sub:{s_source}|prod:{p_source}|seq:{seq_source}|same_reaction_id=True",
                    })
                    triplet_rows.append(row_out)
                    seen_triplets.add(key)
                else:
                    pkey = (s_can, seq)
                    if pkey in existing_pair_set or pkey in seen_pairs:
                        report["filtered"]["deduplicated"] += 1
                        continue

                    row_out = {c: "" for c in schema}
                    row_out.update({
                        "supervision_tier": "silver",
                        "source_origin": "kegg",
                        "source_dataset": source_dataset,
                        "source_role": "kegg_pair_missing_product",
                        "has_sequence": True,
                        "ecnumber": ec,
                        "ec_level3": ec3,
                        "ec_level4": ec4,
                        "substrate_smiles": s_can,
                        "product_smiles": "",
                        "enzyme": "",
                        "reaction": reaction_id,
                        "reaction_id_raw": reaction_id,
                        "sequence_source": seq_source,
                        "resolved_sequence": seq,
                        "resolved_sequence_source": seq_source,
                        "resolved_uniprot": up,
                        "cross_source_completion_status": f"missing_product|sub:{s_source}|seq:{seq_source}|same_reaction_id=True",
                    })
                    pair_rows.append(row_out)
                    seen_pairs.add(pkey)

    report["new_triplets_added"] = len(triplet_rows)
    report["new_pairs_added"] = len(pair_rows)

    append_rows(OUT_TRIPLETS, triplet_rows, schema)
    append_rows(OUT_PAIRS, pair_rows, schema)
    append_rows(OUT_CATALOG_WITH_KEGG, triplet_rows, schema)

    save_json(OUT_REPORT, report)
    save_json(GENE_CACHE_JSON, gene_cache)
    save_json(PUBCHEM_CACHE_JSON, pubchem_cache)
    save_json(UNIPROT_CACHE_JSON, uniprot_cache)

    print(json.dumps({
        "batch_size": batch_size,
        "reaction_tables": [str(p) for p in reaction_tables],
        "triplets_added": len(triplet_rows),
        "pairs_added": len(pair_rows),
        "report": report,
        "out_triplets": str(OUT_TRIPLETS),
        "out_pairs": str(OUT_PAIRS),
        "out_catalog_with_kegg": str(OUT_CATALOG_WITH_KEGG),
        "out_report": str(OUT_REPORT),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch_size", type=int, default=None)
    ap.add_argument("--max_genes_per_ec", type=int, default=5)
    ap.add_argument("--skip_known_reaction_ids", action="store_true", default=True)
    ap.add_argument("--no_skip_known_reaction_ids", dest="skip_known_reaction_ids", action="store_false")
    args = ap.parse_args()
    build(args.batch_size, max_genes_per_ec=args.max_genes_per_ec, skip_known_reaction_ids=args.skip_known_reaction_ids)
