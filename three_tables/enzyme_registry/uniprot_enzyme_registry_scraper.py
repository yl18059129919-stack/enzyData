#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import csv
import json
import os
import re
import sqlite3
import time
from typing import Any, Dict, Iterable, List, Optional, Tuple
from urllib.parse import urlencode

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


# =========================
# Editable Configuration
# =========================
MODE = "all_enzyme_registry"  # "all_enzyme_registry" or "id_list"
INPUT_FILE = "enzyme_registry_ids.txt"
OUTPUT_FILE = r"C:\Users\YangLu\Desktop\data scraping\enzyme_registry_final.csv"
REVIEWED_ONLY = False
MAX_TOTAL_ENTRIES = 40000000
LIMIT_PER_ID = 500
SLEEP_MS = 100

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
PAGE_SIZE = 500
PROGRESS_EVERY = 2000
SQLITE_DB = r"C:\Users\YangLu\enzyme_registry_work.sqlite3"
RESET_DB_ON_START = True

CSV_COLUMNS = [
    "enzyme_registry_id",
    "uniprot_primary",
    "uniprot_all",
    "ncbi_protein_accession",
    "gene_name",
    "protein_name",
    "organism",
    "taxid",
    "ecnumber_raw",
    "ec_level3",
    "ec_level4",
    "sequence",
    "sequence_length",
    "sequence_source",
    "review_status",
    "isoform_status",
    "enzyme_proxy",
    "afdb_model_id",
    "structure_index",
    "structure_source",
    "protein_link_status",
    "notes",
]

# Strict EC4 only
EC_PATTERN = re.compile(r"^\d+\.\d+\.\d+\.\d+$")
# UniProt accession token matcher
UNIPROT_ACC_PATTERN = re.compile(r"^[A-Z0-9]{6,10}(?:-\d+)?$")
# Protein alphabet (includes common ambiguity and selenocysteine/pyrrolysine)
AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYBXZJUO*]+$")


class PipelineStats:
    def __init__(self) -> None:
        self.total_entries = 0
        self.rescued_from_ncbi = 0
        self.dropped_missing_sequence = 0


def create_session() -> requests.Session:
    retry = Retry(
        total=5,
        connect=5,
        read=5,
        status=5,
        backoff_factor=1.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=frozenset(["GET"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session = requests.Session()
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    session.headers.update(
        {
            "Accept": "application/json",
            "User-Agent": "uniprot-enzyme-registry-scraper/3.0",
        }
    )
    return session


def reset_db_file_if_needed(db_path: str) -> None:
    if not RESET_DB_ON_START:
        return
    for suffix in ["", "-wal", "-shm"]:
        p = db_path + suffix
        if os.path.exists(p):
            try:
                os.remove(p)
            except OSError:
                pass


def create_db(db_path: str) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path)
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute("PRAGMA synchronous=NORMAL;")
    conn.execute("PRAGMA temp_store=MEMORY;")
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS proteins (
            uniprot_primary TEXT PRIMARY KEY,
            enzyme_registry_id TEXT NOT NULL,
            uniprot_all TEXT NOT NULL,
            ncbi_protein_accession TEXT NOT NULL,
            gene_name TEXT NOT NULL,
            protein_name TEXT NOT NULL,
            organism TEXT NOT NULL,
            taxid TEXT NOT NULL,
            ecnumber_raw TEXT NOT NULL,
            sequence TEXT NOT NULL,
            sequence_length INTEGER NOT NULL,
            sequence_source TEXT NOT NULL,
            review_status TEXT NOT NULL,
            isoform_status TEXT NOT NULL,
            enzyme_proxy TEXT NOT NULL,
            afdb_model_id TEXT NOT NULL,
            pdb_ids TEXT NOT NULL,
            afdb_ids TEXT NOT NULL,
            protein_link_status TEXT NOT NULL,
            notes TEXT NOT NULL
        )
        """
    )
    return conn


def parse_next_link(link_header: Optional[str]) -> Optional[str]:
    if not link_header:
        return None
    for part in [p.strip() for p in link_header.split(",")]:
        m = re.search(r'<([^>]+)>\s*;\s*rel="next"', part)
        if m:
            return m.group(1)
    return None


def get_json_or_raise(response: requests.Response) -> Dict[str, Any]:
    try:
        return response.json()
    except json.JSONDecodeError as exc:
        preview = response.text[:500].replace("\n", " ")
        raise RuntimeError(
            f"JSON parse failed. status={response.status_code}, url={response.url}, preview={preview}"
        ) from exc


def fetch_entries_paginated(
    session: requests.Session,
    query: str,
    sleep_ms: int,
) -> Iterable[Dict[str, Any]]:
    params = {
        "query": query,
        "format": "json",
        "size": PAGE_SIZE,
    }
    url = UNIPROT_SEARCH_URL + "?" + urlencode(params)

    while url:
        resp = session.get(url, timeout=60)
        if resp.status_code >= 400:
            raise RuntimeError(
                f"HTTP error after retries: status={resp.status_code}, url={url}, body={resp.text[:500]}"
            )

        payload = get_json_or_raise(resp)
        for item in payload.get("results", []):
            yield item

        url = parse_next_link(resp.headers.get("Link"))
        if url and sleep_ms > 0:
            time.sleep(sleep_ms / 1000.0)


def ensure_list(value: Any) -> List[Any]:
    if isinstance(value, list):
        return value
    if value is None:
        return []
    return [value]


def uniq_keep_order(values: Iterable[str]) -> List[str]:
    seen = set()
    out: List[str] = []
    for v in values:
        if v not in seen:
            seen.add(v)
            out.append(v)
    return out


def parse_semicolon_set(value: str) -> List[str]:
    if not value:
        return []
    return [x.strip() for x in value.split(";") if x.strip()]


def merge_semicolon_union(left: str, right: str) -> str:
    merged = uniq_keep_order(parse_semicolon_set(left) + parse_semicolon_set(right))
    return ";".join(merged)


def first_non_empty(old: str, new: str) -> str:
    return old if old else new


def is_uniprot_accession(token: str) -> bool:
    if not token:
        return False
    if token.startswith("NP_") or token.startswith("XP_"):
        return False
    return bool(UNIPROT_ACC_PATTERN.match(token))


def is_valid_ec4(ec: str) -> bool:
    return bool(EC_PATTERN.match(ec.strip()))


def is_valid_protein_sequence(seq: str) -> bool:
    if not seq:
        return False
    return bool(AA_PATTERN.match(seq.upper()))


def extract_ec_from_name_block(name_block: Dict[str, Any]) -> List[str]:
    ecs: List[str] = []
    for ec_obj in ensure_list(name_block.get("ecNumbers")):
        if isinstance(ec_obj, dict):
            value = ec_obj.get("value")
            if isinstance(value, str) and value.strip():
                ecs.append(value.strip())
    return ecs


def extract_ec_from_catalytic_comments(comments: List[Dict[str, Any]]) -> List[str]:
    ecs: List[str] = []
    for c in comments:
        if not isinstance(c, dict) or c.get("commentType") != "CATALYTIC ACTIVITY":
            continue

        reaction = c.get("reaction", {})
        if not isinstance(reaction, dict):
            continue

        ec_raw = reaction.get("ecNumber")
        if isinstance(ec_raw, str):
            if ec_raw.strip():
                ecs.append(ec_raw.strip())
        elif isinstance(ec_raw, dict):
            value = ec_raw.get("value") or ec_raw.get("id")
            if isinstance(value, str) and value.strip():
                ecs.append(value.strip())
        elif isinstance(ec_raw, list):
            for item in ec_raw:
                if isinstance(item, str) and item.strip():
                    ecs.append(item.strip())
                elif isinstance(item, dict):
                    value = item.get("value") or item.get("id")
                    if isinstance(value, str) and value.strip():
                        ecs.append(value.strip())
    return ecs


def collect_strict_ec4(entry: Dict[str, Any]) -> List[str]:
    ecs: List[str] = []

    pd = entry.get("proteinDescription", {})
    if isinstance(pd, dict):
        rec = pd.get("recommendedName", {})
        if isinstance(rec, dict):
            ecs.extend(extract_ec_from_name_block(rec))

        for alt in ensure_list(pd.get("alternativeNames")):
            if isinstance(alt, dict):
                ecs.extend(extract_ec_from_name_block(alt))

        for sub in ensure_list(pd.get("submissionNames")):
            if isinstance(sub, dict):
                ecs.extend(extract_ec_from_name_block(sub))

    comments = ensure_list(entry.get("comments"))
    ecs.extend(extract_ec_from_catalytic_comments(comments))

    cleaned = []
    for ec in uniq_keep_order([e.strip() for e in ecs if isinstance(e, str) and e.strip()]):
        if is_valid_ec4(ec):
            cleaned.append(ec)
    return cleaned


def choose_gene_name(entry: Dict[str, Any]) -> str:
    for g in ensure_list(entry.get("genes")):
        if not isinstance(g, dict):
            continue
        gene_name = g.get("geneName", {})
        if isinstance(gene_name, dict):
            value = gene_name.get("value")
            if isinstance(value, str) and value.strip():
                return value.strip()
    return ""


def choose_protein_name(entry: Dict[str, Any]) -> str:
    pd = entry.get("proteinDescription", {})
    if not isinstance(pd, dict):
        return ""

    rec = pd.get("recommendedName", {})
    if isinstance(rec, dict):
        full = rec.get("fullName", {})
        if isinstance(full, dict):
            value = full.get("value")
            if isinstance(value, str) and value.strip():
                return value.strip()

    for sub in ensure_list(pd.get("submissionNames")):
        if not isinstance(sub, dict):
            continue
        full = sub.get("fullName", {})
        if isinstance(full, dict):
            value = full.get("value")
            if isinstance(value, str) and value.strip():
                return value.strip()

    for alt in ensure_list(pd.get("alternativeNames")):
        if not isinstance(alt, dict):
            continue
        full = alt.get("fullName", {})
        if isinstance(full, dict):
            value = full.get("value")
            if isinstance(value, str) and value.strip():
                return value.strip()

    return ""


def parse_review_status(entry: Dict[str, Any]) -> str:
    entry_type = str(entry.get("entryType", "")).lower()
    if "reviewed" in entry_type and "unreviewed" not in entry_type:
        return "reviewed"
    if "unreviewed" in entry_type:
        return "unreviewed"
    return ""


def has_isoform(entry: Dict[str, Any]) -> bool:
    for c in ensure_list(entry.get("comments")):
        if isinstance(c, dict) and c.get("commentType") == "ALTERNATIVE PRODUCTS":
            return True
    return False


def extract_xrefs(entry: Dict[str, Any]) -> Tuple[List[str], List[str], List[str]]:
    refseq: List[str] = []
    pdb: List[str] = []
    afdb: List[str] = []

    for r in ensure_list(entry.get("uniProtKBCrossReferences")):
        if not isinstance(r, dict):
            continue
        db = str(r.get("database", "")).strip()
        rid = str(r.get("id", "")).strip()
        if not rid:
            continue

        if db == "RefSeq":
            refseq.append(rid)
        elif db == "PDB":
            pdb.append(rid)
        elif db == "AlphaFoldDB":
            afdb.append(rid)

    return uniq_keep_order(refseq), uniq_keep_order(pdb), uniq_keep_order(afdb)


def to_ec_level3(ec_raw: str) -> str:
    out: List[str] = []
    for ec in parse_semicolon_set(ec_raw):
        parts = ec.split(".")
        if len(parts) == 4:
            out.append(".".join(parts[:3]))
    return ";".join(uniq_keep_order(out))


def normalize_uniprot_all(primary: str, secondary_values: List[str]) -> str:
    accs = [primary] + secondary_values
    filtered = [x for x in accs if is_uniprot_accession(x)]
    return ";".join(uniq_keep_order(filtered))


def parse_fasta_to_sequence(fasta_text: str) -> str:
    lines = [line.strip() for line in fasta_text.splitlines() if line.strip()]
    if not lines:
        return ""
    seq_lines = [line for line in lines if not line.startswith(">")]
    return "".join(seq_lines).strip()


def fetch_ncbi_sequence_for_refseq(
    session: requests.Session,
    refseq_ids: List[str],
    ncbi_cache: Dict[str, str],
) -> Tuple[str, str, List[str]]:
    valid_ids = [x for x in refseq_ids if x.startswith("NP_") or x.startswith("XP_")]
    if not valid_ids:
        return "", "", []

    used_id = ""
    for rid in valid_ids:
        if rid in ncbi_cache:
            seq = ncbi_cache[rid]
            if seq:
                used_id = rid
                break
            continue

        params = {
            "db": "protein",
            "id": rid,
            "rettype": "fasta",
            "retmode": "text",
        }
        try:
            resp = session.get(NCBI_EFETCH_URL, params=params, timeout=60)
            if resp.status_code >= 400:
                ncbi_cache[rid] = ""
                continue
            seq = parse_fasta_to_sequence(resp.text)
            if seq:
                ncbi_cache[rid] = seq
                used_id = rid
                break
            ncbi_cache[rid] = ""
        except requests.RequestException:
            ncbi_cache[rid] = ""

    if not used_id:
        return "", "", []

    used_seq = ncbi_cache.get(used_id, "")
    others = [x for x in valid_ids if x != used_id]
    return used_seq, used_id, others


def row_from_entry(
    entry: Dict[str, Any],
    session: requests.Session,
    ncbi_cache: Dict[str, str],
    stats: PipelineStats,
) -> Optional[Dict[str, str]]:
    primary = str(entry.get("primaryAccession", "") or "").strip()
    if not primary:
        return None

    secondary = [
        str(x).strip() for x in ensure_list(entry.get("secondaryAccessions")) if str(x).strip()
    ]

    refseq_ids, pdb_ids, afdb_ids = extract_xrefs(entry)
    legal_ec4 = collect_strict_ec4(entry)
    ec_raw = ";".join(legal_ec4)

    org = entry.get("organism", {}) if isinstance(entry.get("organism"), dict) else {}
    organism = str(org.get("scientificName", "") or "").strip()
    taxid = str(org.get("taxonId", "") or "").strip()

    review_status = parse_review_status(entry)
    isoform_status = "has_isoform" if has_isoform(entry) else "canonical_only"

    seq_obj = entry.get("sequence", {}) if isinstance(entry.get("sequence"), dict) else {}
    sequence = str(seq_obj.get("value", "") or "").strip()
    sequence_source = "UniProtKB"
    notes = ""

    if not sequence:
        ncbi_seq, used_refseq, other_refseq = fetch_ncbi_sequence_for_refseq(session, refseq_ids, ncbi_cache)
        if ncbi_seq:
            sequence = ncbi_seq.strip()
            sequence_source = "NCBI"
            stats.rescued_from_ncbi += 1
            notes = "sequence_from_ncbi"
            if other_refseq:
                notes = notes + ";other_refseq=" + ";".join(other_refseq)
        else:
            stats.dropped_missing_sequence += 1
            return None

    sequence = sequence.upper()
    if not is_valid_protein_sequence(sequence):
        stats.dropped_missing_sequence += 1
        return None

    sequence_length = len(sequence)

    # AFDB dependency on confirmed sequence
    if not sequence:
        afdb_ids = []

    row = {
        "uniprot_primary": primary,
        "enzyme_registry_id": f"UR_{primary}",
        "uniprot_all": normalize_uniprot_all(primary, secondary),
        "ncbi_protein_accession": ";".join(refseq_ids),
        "gene_name": choose_gene_name(entry),
        "protein_name": choose_protein_name(entry),
        "organism": organism,
        "taxid": taxid,
        "ecnumber_raw": ec_raw,
        "sequence": sequence,
        "sequence_length": str(sequence_length),
        "sequence_source": sequence_source,
        "review_status": review_status,
        "isoform_status": isoform_status,
        "enzyme_proxy": "",
        "afdb_model_id": afdb_ids[0] if afdb_ids else "",
        "pdb_ids": ";".join(pdb_ids),
        "afdb_ids": ";".join(afdb_ids),
        "protein_link_status": "linked" if refseq_ids else "unlinked",
        "notes": notes,
    }
    return row


def merge_rows(existing: Dict[str, str], incoming: Dict[str, str]) -> Dict[str, str]:
    merged = dict(existing)

    # Keep first non-empty metadata
    for k in ["gene_name", "protein_name", "organism", "taxid"]:
        merged[k] = first_non_empty(existing.get(k, ""), incoming.get(k, ""))

    merged["uniprot_primary"] = existing["uniprot_primary"]
    merged["enzyme_registry_id"] = f"UR_{existing['uniprot_primary']}"
    merged["enzyme_proxy"] = ""

    # Sequence preference UniProtKB > NCBI; if existing has NCBI and incoming has UniProtKB, replace
    existing_src = existing.get("sequence_source", "")
    incoming_src = incoming.get("sequence_source", "")
    existing_seq = existing.get("sequence", "")
    incoming_seq = incoming.get("sequence", "")

    if existing_seq and incoming_seq:
        if existing_src == "NCBI" and incoming_src == "UniProtKB":
            merged["sequence"] = incoming_seq
            merged["sequence_source"] = "UniProtKB"
            merged["notes"] = incoming.get("notes", "")
        else:
            merged["sequence"] = existing_seq
            merged["sequence_source"] = existing_src or incoming_src
    else:
        merged["sequence"] = first_non_empty(existing_seq, incoming_seq)
        merged["sequence_source"] = first_non_empty(existing_src, incoming_src)
        merged["notes"] = first_non_empty(existing.get("notes", ""), incoming.get("notes", ""))

    merged["sequence_length"] = str(len(merged["sequence"])) if merged["sequence"] else "0"

    # Union fields
    merged["uniprot_all"] = merge_semicolon_union(existing.get("uniprot_all", ""), incoming.get("uniprot_all", ""))
    merged["ncbi_protein_accession"] = merge_semicolon_union(
        existing.get("ncbi_protein_accession", ""), incoming.get("ncbi_protein_accession", "")
    )
    merged["ecnumber_raw"] = merge_semicolon_union(existing.get("ecnumber_raw", ""), incoming.get("ecnumber_raw", ""))
    merged["pdb_ids"] = merge_semicolon_union(existing.get("pdb_ids", ""), incoming.get("pdb_ids", ""))
    merged["afdb_ids"] = merge_semicolon_union(existing.get("afdb_ids", ""), incoming.get("afdb_ids", ""))

    # reviewed has higher priority
    if existing.get("review_status") == "reviewed" or incoming.get("review_status") == "reviewed":
        merged["review_status"] = "reviewed"
    else:
        merged["review_status"] = first_non_empty(existing.get("review_status", ""), incoming.get("review_status", ""))

    # has_isoform has higher priority
    if existing.get("isoform_status") == "has_isoform" or incoming.get("isoform_status") == "has_isoform":
        merged["isoform_status"] = "has_isoform"
    else:
        merged["isoform_status"] = "canonical_only"

    # linked has higher priority
    if existing.get("protein_link_status") == "linked" or incoming.get("protein_link_status") == "linked":
        merged["protein_link_status"] = "linked"
    else:
        merged["protein_link_status"] = "unlinked"

    # Keep first AFDB model ID if present
    merged["afdb_model_id"] = first_non_empty(existing.get("afdb_model_id", ""), incoming.get("afdb_model_id", ""))

    # If no sequence, clear structure fields by rule
    if not merged["sequence"]:
        merged["afdb_model_id"] = ""
        merged["afdb_ids"] = ""

    return merged


def get_existing_row(conn: sqlite3.Connection, primary: str) -> Optional[Dict[str, str]]:
    cur = conn.execute(
        """
        SELECT uniprot_primary, enzyme_registry_id, uniprot_all, ncbi_protein_accession,
               gene_name, protein_name, organism, taxid, ecnumber_raw, sequence,
               sequence_length, sequence_source, review_status, isoform_status,
               enzyme_proxy, afdb_model_id, pdb_ids, afdb_ids, protein_link_status, notes
        FROM proteins
        WHERE uniprot_primary = ?
        """,
        (primary,),
    )
    row = cur.fetchone()
    if row is None:
        return None

    keys = [
        "uniprot_primary",
        "enzyme_registry_id",
        "uniprot_all",
        "ncbi_protein_accession",
        "gene_name",
        "protein_name",
        "organism",
        "taxid",
        "ecnumber_raw",
        "sequence",
        "sequence_length",
        "sequence_source",
        "review_status",
        "isoform_status",
        "enzyme_proxy",
        "afdb_model_id",
        "pdb_ids",
        "afdb_ids",
        "protein_link_status",
        "notes",
    ]
    return {k: str(v) if v is not None else "" for k, v in zip(keys, row)}


def upsert_row(conn: sqlite3.Connection, row: Dict[str, str]) -> bool:
    primary = row["uniprot_primary"]
    existing = get_existing_row(conn, primary)

    if existing is None:
        conn.execute(
            """
            INSERT INTO proteins (
                uniprot_primary, enzyme_registry_id, uniprot_all, ncbi_protein_accession,
                gene_name, protein_name, organism, taxid, ecnumber_raw, sequence,
                sequence_length, sequence_source, review_status, isoform_status,
                enzyme_proxy, afdb_model_id, pdb_ids, afdb_ids, protein_link_status, notes
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                row["uniprot_primary"],
                row["enzyme_registry_id"],
                row["uniprot_all"],
                row["ncbi_protein_accession"],
                row["gene_name"],
                row["protein_name"],
                row["organism"],
                row["taxid"],
                row["ecnumber_raw"],
                row["sequence"],
                int(row["sequence_length"]),
                row["sequence_source"],
                row["review_status"],
                row["isoform_status"],
                row["enzyme_proxy"],
                row["afdb_model_id"],
                row["pdb_ids"],
                row["afdb_ids"],
                row["protein_link_status"],
                row["notes"],
            ),
        )
        return True

    merged = merge_rows(existing, row)
    conn.execute(
        """
        UPDATE proteins
        SET enzyme_registry_id = ?, uniprot_all = ?, ncbi_protein_accession = ?,
            gene_name = ?, protein_name = ?, organism = ?, taxid = ?, ecnumber_raw = ?,
            sequence = ?, sequence_length = ?, sequence_source = ?, review_status = ?,
            isoform_status = ?, enzyme_proxy = ?, afdb_model_id = ?, pdb_ids = ?,
            afdb_ids = ?, protein_link_status = ?, notes = ?
        WHERE uniprot_primary = ?
        """,
        (
            merged["enzyme_registry_id"],
            merged["uniprot_all"],
            merged["ncbi_protein_accession"],
            merged["gene_name"],
            merged["protein_name"],
            merged["organism"],
            merged["taxid"],
            merged["ecnumber_raw"],
            merged["sequence"],
            int(merged["sequence_length"]),
            merged["sequence_source"],
            merged["review_status"],
            merged["isoform_status"],
            merged["enzyme_proxy"],
            merged["afdb_model_id"],
            merged["pdb_ids"],
            merged["afdb_ids"],
            merged["protein_link_status"],
            merged["notes"],
            merged["uniprot_primary"],
        ),
    )
    return False


def read_id_list(input_file: str) -> List[str]:
    ids: List[str] = []
    with open(input_file, "r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            ids.append(line)
    return ids


def collect_to_db(
    session: requests.Session,
    conn: sqlite3.Connection,
    stats: PipelineStats,
) -> Tuple[int, int]:
    unique_proteins = 0
    ncbi_cache: Dict[str, str] = {}

    if MODE == "all_enzyme_registry":
        queries = ["(ec:*) AND reviewed:true"] if REVIEWED_ONLY else [
            "(ec:*) AND reviewed:true",
            "(ec:*) AND reviewed:false",
        ]

        for query in queries:
            for entry in fetch_entries_paginated(session, query, SLEEP_MS):
                if stats.total_entries >= MAX_TOTAL_ENTRIES:
                    conn.commit()
                    return stats.total_entries, unique_proteins

                stats.total_entries += 1
                row = row_from_entry(entry, session, ncbi_cache, stats)
                if row is None:
                    continue

                inserted = upsert_row(conn, row)
                if inserted:
                    unique_proteins += 1

                if stats.total_entries % PROGRESS_EVERY == 0:
                    conn.commit()
                    print(
                        "[progress] "
                        f"entries={stats.total_entries}, "
                        f"unique_proteins={unique_proteins}, "
                        f"rescued_from_ncbi={stats.rescued_from_ncbi}, "
                        f"dropped_missing_sequence={stats.dropped_missing_sequence}"
                    )

    elif MODE == "id_list":
        ids = read_id_list(INPUT_FILE)
        if not ids:
            raise RuntimeError(f"No valid IDs found in INPUT_FILE: {INPUT_FILE}")

        for ec_id in ids:
            query = f"(ec:{ec_id}) AND reviewed:true" if REVIEWED_ONLY else f"(ec:{ec_id})"
            per_id = 0
            for entry in fetch_entries_paginated(session, query, SLEEP_MS):
                if per_id >= LIMIT_PER_ID:
                    break

                stats.total_entries += 1
                per_id += 1
                row = row_from_entry(entry, session, ncbi_cache, stats)
                if row is None:
                    continue

                inserted = upsert_row(conn, row)
                if inserted:
                    unique_proteins += 1

                if stats.total_entries % PROGRESS_EVERY == 0:
                    conn.commit()
                    print(
                        "[progress] "
                        f"entries={stats.total_entries}, "
                        f"unique_proteins={unique_proteins}, "
                        f"rescued_from_ncbi={stats.rescued_from_ncbi}, "
                        f"dropped_missing_sequence={stats.dropped_missing_sequence}"
                    )

            print(f"[id done] {ec_id}: entries={per_id}")
    else:
        raise ValueError('MODE must be "all_enzyme_registry" or "id_list"')

    conn.commit()
    return stats.total_entries, unique_proteins


def finalize_row_for_csv(db_row: Tuple[Any, ...]) -> Dict[str, str]:
    (
        uniprot_primary,
        enzyme_registry_id,
        uniprot_all,
        ncbi_protein_accession,
        gene_name,
        protein_name,
        organism,
        taxid,
        ecnumber_raw,
        sequence,
        sequence_length,
        sequence_source,
        review_status,
        isoform_status,
        enzyme_proxy,
        afdb_model_id,
        pdb_ids,
        afdb_ids,
        protein_link_status,
        notes,
    ) = db_row

    primary = str(uniprot_primary or "")
    sequence_str = str(sequence or "").strip().upper()
    if not sequence_str:
        raise RuntimeError(f"Validation failed: empty sequence for {primary}")
    if not is_valid_protein_sequence(sequence_str):
        raise RuntimeError(f"Validation failed: invalid AA sequence for {primary}")

    seq_len = len(sequence_str)

    # Strict EC validation
    ec4_list = [ec for ec in parse_semicolon_set(str(ecnumber_raw or "")) if is_valid_ec4(ec)]
    ec4_list = uniq_keep_order(ec4_list)
    for ec in ec4_list:
        if not is_valid_ec4(ec):
            raise RuntimeError(f"Validation failed: invalid EC {ec} for {primary}")

    ec_raw = ";".join(ec4_list)
    ec_level4 = ec_raw
    ec_level3 = to_ec_level3(ec_raw)

    # Normalize UniProt accession list, remove RefSeq
    uni_all = [x for x in parse_semicolon_set(str(uniprot_all or "")) if is_uniprot_accession(x)]
    uni_all = uniq_keep_order(uni_all)
    if primary and primary not in uni_all:
        uni_all.insert(0, primary)

    # Keep RefSeq only in ncbi field
    refseq_only = [
        x for x in parse_semicolon_set(str(ncbi_protein_accession or "")) if x.startswith("NP_") or x.startswith("XP_")
    ]
    refseq_only = uniq_keep_order(refseq_only)

    # AFDB dependency rule
    pdb_list = uniq_keep_order(parse_semicolon_set(str(pdb_ids or "")))
    afdb_list = uniq_keep_order(parse_semicolon_set(str(afdb_ids or "")))
    afdb_model = str(afdb_model_id or "")
    if not sequence_str:
        afdb_model = ""
        afdb_list = []

    structure_index = len(pdb_list) + len(afdb_list)
    structure_source = f"PDB:{len(pdb_list)};AFDB:{len(afdb_list)}"

    sequence_source_final = str(sequence_source or "").strip()
    if sequence_source_final not in {"UniProtKB", "NCBI"}:
        sequence_source_final = "UniProtKB"

    enzyme_proxy_final = "" if primary else str(enzyme_proxy or "")
    protein_link_status_final = "linked" if refseq_only else "unlinked"

    return {
        "enzyme_registry_id": f"UR_{primary}",
        "uniprot_primary": primary,
        "uniprot_all": ";".join(uni_all),
        "ncbi_protein_accession": ";".join(refseq_only),
        "gene_name": str(gene_name or ""),
        "protein_name": str(protein_name or ""),
        "organism": str(organism or ""),
        "taxid": str(taxid or ""),
        "ecnumber_raw": ec_raw,
        "ec_level3": ec_level3,
        "ec_level4": ec_level4,
        "sequence": sequence_str,
        "sequence_length": str(seq_len),
        "sequence_source": sequence_source_final,
        "review_status": str(review_status or ""),
        "isoform_status": str(isoform_status or "canonical_only"),
        "enzyme_proxy": enzyme_proxy_final,
        "afdb_model_id": afdb_model,
        "structure_index": str(structure_index),
        "structure_source": structure_source,
        "protein_link_status": protein_link_status_final,
        "notes": str(notes or ""),
    }


def export_csv_with_validation(conn: sqlite3.Connection, output_file: str) -> int:
    cur = conn.execute(
        """
        SELECT uniprot_primary, enzyme_registry_id, uniprot_all, ncbi_protein_accession,
               gene_name, protein_name, organism, taxid, ecnumber_raw, sequence,
               sequence_length, sequence_source, review_status, isoform_status,
               enzyme_proxy, afdb_model_id, pdb_ids, afdb_ids, protein_link_status, notes
        FROM proteins
        ORDER BY uniprot_primary
        """
    )

    written = 0
    seen_primary = set()
    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore")
        writer.writeheader()

        for db_row in cur:
            final_row = finalize_row_for_csv(db_row)
            primary = final_row["uniprot_primary"]

            # Final guarantees
            if primary in seen_primary:
                raise RuntimeError(f"Validation failed: duplicate uniprot_primary {primary}")
            seen_primary.add(primary)

            if not final_row["sequence"]:
                raise RuntimeError(f"Validation failed: empty sequence {primary}")

            if final_row["sequence_source"] not in {"UniProtKB", "NCBI"}:
                raise RuntimeError(f"Validation failed: bad sequence_source for {primary}")

            for ec in parse_semicolon_set(final_row["ecnumber_raw"]):
                if not is_valid_ec4(ec):
                    raise RuntimeError(f"Validation failed: invalid EC {ec} in {primary}")

            if final_row["afdb_model_id"] and not final_row["sequence"]:
                raise RuntimeError(f"Validation failed: afdb set without sequence for {primary}")

            writer.writerow(final_row)
            written += 1

    return written


def main() -> None:
    out_dir = os.path.dirname(OUTPUT_FILE)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    reset_db_file_if_needed(SQLITE_DB)

    print("Starting UniProt enzyme registry scraper...")
    print(
        f"MODE={MODE}, OUTPUT_FILE={OUTPUT_FILE}, REVIEWED_ONLY={REVIEWED_ONLY}, "
        f"MAX_TOTAL_ENTRIES={MAX_TOTAL_ENTRIES}, LIMIT_PER_ID={LIMIT_PER_ID}, SLEEP_MS={SLEEP_MS}"
    )

    session = create_session()
    conn = create_db(SQLITE_DB)
    stats = PipelineStats()

    try:
        processed_entries, unique_proteins = collect_to_db(session, conn, stats)
        written_rows = export_csv_with_validation(conn, OUTPUT_FILE)

        print("Done.")
        print(f"Total entries processed: {processed_entries}")
        print(f"Unique proteins stored: {unique_proteins}")
        print(f"Total CSV rows written: {written_rows}")
        print(f"CSV output: {OUTPUT_FILE}")
        print(f"rescued_from_ncbi: {stats.rescued_from_ncbi}")
        print(f"dropped_due_to_missing_sequence: {stats.dropped_missing_sequence}")
        print("QA passed: one protein one row, non-empty sequence, strict EC4")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
