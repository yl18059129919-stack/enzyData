#!/usr/bin/env python3
"""Build enzyme_registry_final_updated.csv from guide-aligned multi-source enrichment.

Pipeline overview (guide aligned):
1) Start from seed enzyme registry rows (UniProt candidates + EC/proxy hints)
2) Resolve canonical UniProt entry (reviewed > unreviewed; has sequence preferred)
3) Enrich with UniProt fields (sequence, taxonomy, gene/protein names, ECs, crossrefs)
4) Rescue NCBI protein accessions from UniProt RefSeq crossrefs; optional NCBI fallback query
5) Attach AFDB/PDB structural flags from cross-references
6) Normalize and explode EC list into one-row-per-enzyme_proxy key
7) Apply deduplication and stable ordering, then write CSV + source JSON + summary JSON

Notes:
- Uses cache-first HTTP calls and hard caps/timeouts for reliability.
- Produces the same target schema as enzyme_registry_final_updated.csv.
- This reconstructs an executable pipeline, not the previously deleted original script.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
from urllib.error import HTTPError, URLError
from urllib.parse import quote_plus
from urllib.request import Request, urlopen

TARGET_HEADERS: List[str] = [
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

EC_PATTERN = re.compile(r"^\d+\.\d+\.\d+\.[\d-]+$")


@dataclass
class UniProtProfile:
    accession: str
    secondary_accessions: List[str]
    reviewed: str
    sequence: str
    sequence_length: int
    organism: str
    taxid: str
    gene_name: str
    protein_name: str
    isoform_status: str
    ec_numbers: List[str]
    refseq_accessions: List[str]
    has_pdb: bool
    has_afdb: bool


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build enzyme_registry_final_updated.csv from seed registry + UniProt/NCBI/AFDB enrichment"
    )
    parser.add_argument(
        "--input-csv",
        default="enzyme_registry.csv",
        help="Seed enzyme registry CSV path (default: enzyme_registry.csv)",
    )
    parser.add_argument(
        "--output-csv",
        default="enzyme_registry_final_updated.csv",
        help="Output CSV path (default: enzyme_registry_final_updated.csv)",
    )
    parser.add_argument(
        "--source-json",
        default="enzyme_registry_final_updated.source.json",
        help="Output source snapshot JSON path (default: enzyme_registry_final_updated.source.json)",
    )
    parser.add_argument(
        "--summary-json",
        default="enzyme_registry_build_summary.json",
        help="Output build summary JSON path",
    )
    parser.add_argument(
        "--cache-dir",
        default=".cache/enzyme_registry",
        help="Cache directory for API payloads",
    )
    parser.add_argument(
        "--request-timeout-seconds",
        type=int,
        default=15,
        help="HTTP timeout per request",
    )
    parser.add_argument(
        "--max-online-queries",
        type=int,
        default=3500,
        help="Hard cap for online API queries (cache hits do not count)",
    )
    parser.add_argument(
        "--sleep-ms",
        type=int,
        default=70,
        help="Sleep between online calls to avoid endpoint overload",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Offline mode: read cache only; do not call external APIs",
    )
    parser.add_argument(
        "--disable-ncbi-fallback",
        action="store_true",
        help="Disable NCBI eutils fallback queries when RefSeq crossrefs are missing",
    )
    parser.add_argument(
        "--limit-seed-rows",
        type=int,
        default=0,
        help="For debugging: only process first N seed rows (0 means all)",
    )
    return parser.parse_args()


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        return [dict(r) for r in reader]


def split_tokens(text: str) -> List[str]:
    if not text:
        return []
    tmp = text.replace("|", ";").replace(",", ";")
    parts = [p.strip() for p in tmp.split(";") if p.strip()]
    return dedup_preserve(parts)


def dedup_preserve(items: Iterable[str]) -> List[str]:
    out: List[str] = []
    seen = set()
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def normalize_ec_token(token: str) -> str:
    t = token.strip()
    if not t:
        return ""
    t = t.replace(" ", "")
    t = t.replace("EC:", "").replace("ec:", "")
    if re.match(r"^\d+\.\d+\.\d+$", t):
        t = t + ".-"
    return t


def split_ec_numbers(raw: str) -> List[str]:
    tokens = [normalize_ec_token(x) for x in split_tokens(raw)]
    tokens = [x for x in tokens if x and EC_PATTERN.match(x)]
    return dedup_preserve(tokens)


def ec_level3_from_ec(ec: str) -> str:
    parts = ec.split(".")
    if len(parts) != 4:
        return ""
    return ".".join(parts[:3])


def http_get_json(
    url: str,
    timeout_seconds: int,
    user_agent: str,
    offline: bool,
    cache_path: Path,
    online_budget: Dict[str, int],
    sleep_ms: int,
) -> Optional[dict]:
    if cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            return None

    if offline:
        return None

    if online_budget["used"] >= online_budget["max"]:
        return None

    req = Request(url, headers={"User-Agent": user_agent, "Accept": "application/json"})
    try:
        with urlopen(req, timeout=timeout_seconds) as resp:
            content = resp.read().decode("utf-8")
        payload = json.loads(content)
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        online_budget["used"] += 1
        if sleep_ms > 0:
            time.sleep(sleep_ms / 1000.0)
        return payload
    except (HTTPError, URLError, TimeoutError, json.JSONDecodeError):
        return None


def parse_uniprot_profile(payload: dict) -> UniProtProfile:
    accession = str(payload.get("primaryAccession", "") or "")
    secondary_accessions = [str(x) for x in payload.get("secondaryAccessions", []) if str(x).strip()]

    entry_type = str(payload.get("entryType", "") or "")
    reviewed = "reviewed" if "reviewed" in entry_type.lower() else "unreviewed"

    seq_obj = payload.get("sequence") or {}
    sequence = str(seq_obj.get("value", "") or "")
    sequence_length = int(seq_obj.get("length", 0) or 0)

    org_obj = payload.get("organism") or {}
    organism = str(org_obj.get("scientificName", "") or "")
    taxid = str(org_obj.get("taxonId", "") or "")

    gene_name = ""
    genes = payload.get("genes") or []
    for g in genes:
        gname = (g or {}).get("geneName") or {}
        v = str(gname.get("value", "") or "")
        if v:
            gene_name = v
            break

    protein_name = ""
    pdesc = payload.get("proteinDescription") or {}
    rec = pdesc.get("recommendedName") or {}
    full = rec.get("fullName") or {}
    protein_name = str(full.get("value", "") or "")
    if not protein_name:
        subs = pdesc.get("submissionNames") or []
        if subs:
            full2 = (subs[0] or {}).get("fullName") or {}
            protein_name = str(full2.get("value", "") or "")

    isoform_status = "canonical_only"
    comments = payload.get("comments") or []
    for c in comments:
        if str((c or {}).get("commentType", "")).upper() == "ALTERNATIVE PRODUCTS":
            isoform_status = "has_isoform"
            break

    ec_numbers: List[str] = []

    def collect_ecs(name_obj: dict) -> None:
        ecs = name_obj.get("ecNumbers") or []
        for item in ecs:
            val = str((item or {}).get("value", "") or "")
            if val:
                ec_numbers.append(normalize_ec_token(val))

    collect_ecs(rec)
    for alt in pdesc.get("alternativeNames") or []:
        collect_ecs(alt or {})
    for sub in pdesc.get("submissionNames") or []:
        collect_ecs(sub or {})
    ec_numbers = [e for e in dedup_preserve(ec_numbers) if e and EC_PATTERN.match(e)]

    refseq_accessions: List[str] = []
    has_pdb = False
    has_afdb = False
    for xref in payload.get("uniProtKBCrossReferences") or []:
        db = str((xref or {}).get("database", "") or "")
        xid = str((xref or {}).get("id", "") or "")
        if db == "RefSeq" and xid:
            # RefSeq may include isoform suffix; keep accession.version-like prefix
            refseq_accessions.append(xid)
        if db == "PDB":
            has_pdb = True
        if db in {"AlphaFoldDB", "AlphaFold Protein Structure Database"}:
            has_afdb = True

    refseq_accessions = dedup_preserve(refseq_accessions)

    return UniProtProfile(
        accession=accession,
        secondary_accessions=secondary_accessions,
        reviewed=reviewed,
        sequence=sequence,
        sequence_length=sequence_length,
        organism=organism,
        taxid=taxid,
        gene_name=gene_name,
        protein_name=protein_name,
        isoform_status=isoform_status,
        ec_numbers=ec_numbers,
        refseq_accessions=refseq_accessions,
        has_pdb=has_pdb,
        has_afdb=has_afdb,
    )


def fetch_uniprot_profile(
    accession: str,
    cache_dir: Path,
    timeout_seconds: int,
    user_agent: str,
    offline: bool,
    online_budget: Dict[str, int],
    sleep_ms: int,
) -> Optional[UniProtProfile]:
    clean = accession.strip()
    if not clean:
        return None
    cache_path = cache_dir / "uniprot" / f"{clean}.json"
    url = f"https://rest.uniprot.org/uniprotkb/{quote_plus(clean)}.json"
    payload = http_get_json(
        url=url,
        timeout_seconds=timeout_seconds,
        user_agent=user_agent,
        offline=offline,
        cache_path=cache_path,
        online_budget=online_budget,
        sleep_ms=sleep_ms,
    )
    if not payload:
        return None
    try:
        return parse_uniprot_profile(payload)
    except Exception:
        return None


def fetch_ncbi_accession_fallback(
    gene_name: str,
    organism: str,
    cache_dir: Path,
    timeout_seconds: int,
    user_agent: str,
    offline: bool,
    online_budget: Dict[str, int],
    sleep_ms: int,
) -> List[str]:
    if not gene_name or not organism:
        return []

    key = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{gene_name}__{organism}")
    cache_path = cache_dir / "ncbi" / f"{key}.json"

    term = f"{gene_name}[Gene Name] AND {organism}[Organism]"
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=protein&retmode=json&retmax=5&term={quote_plus(term)}"
    )
    payload = http_get_json(
        url=url,
        timeout_seconds=timeout_seconds,
        user_agent=user_agent,
        offline=offline,
        cache_path=cache_path,
        online_budget=online_budget,
        sleep_ms=sleep_ms,
    )
    if not payload:
        return []

    ids = ((payload.get("esearchresult") or {}).get("idlist") or [])[:5]
    if not ids:
        return []

    # Map IDs to accession.version via esummary.
    joined = ",".join(ids)
    sum_cache = cache_dir / "ncbi" / f"{key}__summary.json"
    sum_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=protein&retmode=json&id={quote_plus(joined)}"
    )
    summary = http_get_json(
        url=sum_url,
        timeout_seconds=timeout_seconds,
        user_agent=user_agent,
        offline=offline,
        cache_path=sum_cache,
        online_budget=online_budget,
        sleep_ms=sleep_ms,
    )
    if not summary:
        return []

    result = summary.get("result") or {}
    out: List[str] = []
    for pid in ids:
        obj = result.get(str(pid)) or {}
        val = str(obj.get("accessionversion", "") or "")
        if val:
            out.append(val)
    return dedup_preserve(out)


def choose_best_profile(
    seed_primary: str,
    candidates: List[str],
    profile_map: Dict[str, UniProtProfile],
) -> Optional[UniProtProfile]:
    if seed_primary in profile_map:
        p = profile_map[seed_primary]
        if p.sequence:
            return p

    ranked: List[Tuple[int, int, UniProtProfile]] = []
    for idx, acc in enumerate(candidates):
        p = profile_map.get(acc)
        if not p:
            continue
        score_reviewed = 1 if p.reviewed == "reviewed" else 0
        score_seq = 1 if p.sequence else 0
        ranked.append((score_reviewed * 10 + score_seq, -idx, p))

    if not ranked:
        return None

    ranked.sort(reverse=True, key=lambda x: (x[0], x[1]))
    return ranked[0][2]


def build_base_row(seed: Dict[str, str], profile: Optional[UniProtProfile], fallback_ncbi: List[str]) -> Dict[str, str]:
    seed_up_primary = (seed.get("uniprot_primary") or "").strip()
    seed_up_all = split_tokens(seed.get("uniprot_all") or "")

    ec_from_seed = split_ec_numbers(seed.get("ecnumber_raw") or "")

    if profile:
        uniprot_primary = profile.accession or seed_up_primary
        merged_uniprot_all = dedup_preserve([uniprot_primary] + seed_up_all + profile.secondary_accessions)

        ec_all = dedup_preserve(ec_from_seed + profile.ec_numbers)
        ec_raw = ";".join(ec_all)

        ncbi_acc = dedup_preserve(profile.refseq_accessions + fallback_ncbi)
        ncbi_raw = ";".join(ncbi_acc)

        structure_tags: List[str] = []
        if profile.has_pdb:
            structure_tags.append("PDB")
        if profile.has_afdb or profile.sequence:
            structure_tags.append("AlphaFoldDB")
        structure_source = ";".join(dedup_preserve(structure_tags))

        return {
            "enzyme_registry_id": "",
            "uniprot_primary": uniprot_primary,
            "uniprot_all": ";".join(merged_uniprot_all),
            "ncbi_protein_accession": ncbi_raw,
            "gene_name": profile.gene_name,
            "protein_name": profile.protein_name,
            "organism": profile.organism,
            "taxid": profile.taxid,
            "ecnumber_raw": ec_raw,
            "ec_level3": "",
            "ec_level4": "",
            "sequence": profile.sequence,
            "sequence_length": str(profile.sequence_length if profile.sequence_length else len(profile.sequence or "")),
            "sequence_source": "UniProtKB" if profile.sequence else "",
            "review_status": profile.reviewed,
            "isoform_status": profile.isoform_status,
            "enzyme_proxy": "",
            "afdb_model_id": uniprot_primary if profile.sequence else "",
            "structure_index": "0",
            "structure_source": structure_source,
            "protein_link_status": "linked" if profile.sequence else "proxy-only",
            "notes": "",
        }

    # Proxy-only fallback when UniProt resolution fails.
    ec_raw = ";".join(ec_from_seed)
    return {
        "enzyme_registry_id": "",
        "uniprot_primary": seed_up_primary,
        "uniprot_all": ";".join(seed_up_all),
        "ncbi_protein_accession": ";".join(fallback_ncbi),
        "gene_name": "",
        "protein_name": "",
        "organism": (seed.get("organism") or "").strip(),
        "taxid": (seed.get("taxid") or "").strip(),
        "ecnumber_raw": ec_raw,
        "ec_level3": "",
        "ec_level4": "",
        "sequence": "",
        "sequence_length": "0",
        "sequence_source": "",
        "review_status": "unknown",
        "isoform_status": "unknown",
        "enzyme_proxy": "",
        "afdb_model_id": "",
        "structure_index": "0",
        "structure_source": "",
        "protein_link_status": "proxy-only",
        "notes": "uniprot_resolution_failed",
    }


def explode_base_row(base: Dict[str, str]) -> List[Dict[str, str]]:
    ecs = split_ec_numbers(base.get("ecnumber_raw", ""))
    out: List[Dict[str, str]] = []

    if ecs:
        for ec in ecs:
            row = dict(base)
            row["enzyme_registry_id"] = ec
            row["enzyme_proxy"] = ec
            row["ec_level4"] = ec
            row["ec_level3"] = ec_level3_from_ec(ec)
            out.append(row)
    else:
        row = dict(base)
        primary = row.get("uniprot_primary", "")
        row["enzyme_registry_id"] = f"UP_{primary}" if primary else "UNRESOLVED_PROXY"
        row["enzyme_proxy"] = row["enzyme_registry_id"]
        row["ec_level3"] = ""
        row["ec_level4"] = ""
        out.append(row)

    return out


def deduplicate_rows(rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    # Keep best representative per (enzyme_registry_id, uniprot_primary, sequence).
    best: Dict[Tuple[str, str, str], Dict[str, str]] = {}

    def score(r: Dict[str, str]) -> Tuple[int, int, int]:
        return (
            1 if r.get("protein_link_status") == "linked" else 0,
            1 if r.get("review_status") == "reviewed" else 0,
            len(r.get("sequence") or ""),
        )

    for row in rows:
        key = (
            row.get("enzyme_registry_id", ""),
            row.get("uniprot_primary", ""),
            row.get("sequence", ""),
        )
        if key not in best or score(row) > score(best[key]):
            best[key] = row

    merged = list(best.values())

    # Secondary dedup by strict full-row projection in target header order.
    seen = set()
    out: List[Dict[str, str]] = []
    for row in merged:
        sig = tuple(row.get(h, "") for h in TARGET_HEADERS)
        if sig not in seen:
            seen.add(sig)
            out.append(row)

    return out


def sort_rows(rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    def key(row: Dict[str, str]) -> Tuple[str, str, str]:
        return (
            row.get("enzyme_registry_id", ""),
            row.get("uniprot_primary", ""),
            row.get("organism", ""),
        )

    return sorted(rows, key=key)


def assign_structure_index(rows: List[Dict[str, str]]) -> None:
    for idx, row in enumerate(rows, start=1):
        row["structure_index"] = str(idx)


def write_csv(path: Path, rows: Sequence[Dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=TARGET_HEADERS)
        writer.writeheader()
        for row in rows:
            writer.writerow({h: row.get(h, "") for h in TARGET_HEADERS})


def build_source_json(path: Path, output_csv_path: Path, rows: Sequence[Dict[str, str]]) -> None:
    header = ",".join(TARGET_HEADERS)
    raw_lines = [header]
    for row in rows:
        values = []
        for h in TARGET_HEADERS:
            v = row.get(h, "")
            if any(ch in v for ch in [",", "\n", "\r", '"']):
                vv = v.replace('"', '""')
                v = f'"{vv}"'
            values.append(v)
        raw_lines.append(",".join(values))

    payload = {
        "schema_version": "1.0",
        "source_csv_name": output_csv_path.name,
        "encoding": "utf-8",
        "line_ending": "LF",
        "header": header,
        "headers": TARGET_HEADERS,
        "raw_lines": raw_lines,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def write_summary_json(path: Path, summary: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")


def main() -> None:
    args = parse_args()

    input_path = Path(args.input_csv)
    output_path = Path(args.output_csv)
    source_json_path = Path(args.source_json)
    summary_json_path = Path(args.summary_json)
    cache_dir = Path(args.cache_dir)

    seeds = read_csv_rows(input_path)
    if args.limit_seed_rows > 0:
        seeds = seeds[: args.limit_seed_rows]

    online_budget = {"used": 0, "max": max(0, int(args.max_online_queries))}
    user_agent = "enzyme-registry-builder/1.0 (local rebuild)"

    all_rows: List[Dict[str, str]] = []
    stat = {
        "seed_rows": len(seeds),
        "resolved_uniprot_rows": 0,
        "proxy_only_rows": 0,
        "exploded_rows_before_dedup": 0,
        "final_rows": 0,
        "online_queries_used": 0,
        "online_queries_max": online_budget["max"],
        "offline": bool(args.offline),
    }

    for seed in seeds:
        seed_primary = (seed.get("uniprot_primary") or "").strip()
        seed_all = split_tokens(seed.get("uniprot_all") or "")
        candidates = dedup_preserve([seed_primary] + seed_all)
        candidates = [c for c in candidates if c]

        profile_map: Dict[str, UniProtProfile] = {}
        for acc in candidates:
            p = fetch_uniprot_profile(
                accession=acc,
                cache_dir=cache_dir,
                timeout_seconds=args.request_timeout_seconds,
                user_agent=user_agent,
                offline=args.offline,
                online_budget=online_budget,
                sleep_ms=args.sleep_ms,
            )
            if p:
                profile_map[acc] = p

        best = choose_best_profile(seed_primary=seed_primary, candidates=candidates, profile_map=profile_map)

        fallback_ncbi: List[str] = []
        if best and not best.refseq_accessions and not args.disable_ncbi_fallback:
            fallback_ncbi = fetch_ncbi_accession_fallback(
                gene_name=best.gene_name,
                organism=best.organism,
                cache_dir=cache_dir,
                timeout_seconds=args.request_timeout_seconds,
                user_agent=user_agent,
                offline=args.offline,
                online_budget=online_budget,
                sleep_ms=args.sleep_ms,
            )

        base = build_base_row(seed=seed, profile=best, fallback_ncbi=fallback_ncbi)
        exploded = explode_base_row(base)

        if best and base.get("protein_link_status") == "linked":
            stat["resolved_uniprot_rows"] += 1
        else:
            stat["proxy_only_rows"] += 1

        all_rows.extend(exploded)

    stat["exploded_rows_before_dedup"] = len(all_rows)

    deduped = deduplicate_rows(all_rows)
    sorted_rows = sort_rows(deduped)
    assign_structure_index(sorted_rows)

    stat["final_rows"] = len(sorted_rows)
    stat["online_queries_used"] = online_budget["used"]

    write_csv(output_path, sorted_rows)
    build_source_json(source_json_path, output_path, sorted_rows)
    write_summary_json(summary_json_path, stat)

    print(f"INPUT={input_path}")
    print(f"OUTPUT={output_path}")
    print(f"SOURCE_JSON={source_json_path}")
    print(f"SUMMARY_JSON={summary_json_path}")
    print(f"SEED_ROWS={stat['seed_rows']}")
    print(f"FINAL_ROWS={stat['final_rows']}")
    print(f"ONLINE_QUERIES_USED={stat['online_queries_used']}")


if __name__ == "__main__":
    main()
