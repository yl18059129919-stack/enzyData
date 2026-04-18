import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Set, Tuple

BASE = Path(r"C:\Users\YangLu\Desktop\data scraping")
INPUT_PRIMARY = BASE / "sabio_triplets_dedup_primary.csv"
INPUT_EVIDENCE = BASE / "sabio_triplets_with_evidence.csv"
INPUT_REGISTRY = BASE / "enzyme_registry_final_updated.csv"
INPUT_LINKAGE = BASE / "reaction_linkage_enriched.csv"
INPUT_CATALOG = Path(r"C:\Users\YangLu\Desktop\selectivity_moe_trainable\v1\selectivity_moe_trainable_catalog.csv")

OUT_CSV = BASE / "sabio_triplets_final_aligned_2026-04-01.csv"
OUT_REPORT = BASE / "sabio_triplets_final_aligned_report_2026-04-01.json"

AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")

FINAL_COLUMNS = [
    "source_origin",
    "source_dataset",
    "source_role",
    "has_sequence",
    "ecnumber",
    "ec_level3",
    "ec_level4",
    "substrate_smiles",
    "product_smiles",
    "candidate_sites",
    "true_site",
    "n_candidates",
    "enzyme",
    "reaction",
    "uniprot_primary",
    "sequence_source",
    "structure_index",
    "reaction_id",
    "quality_score",
    "quality_bucket",
]

COFACTOR_TOKENS = {
    "atp", "adp", "amp", "nadh", "nadph", "nad", "nadp", "coa", "coenzyme a",
    "h2o", "water", "oxygen", "o2", "phosphate", "orthophosphate", "pyrophosphate",
}
COFACTOR_SMILES = {"O", "O=O"}


def s(v) -> str:
    if v is None:
        return ""
    t = str(v).strip()
    if t.lower() in {"", "nan", "none", "null"}:
        return ""
    return t


def is_sequence(seq: str) -> bool:
    seq = s(seq)
    return len(seq) >= 30 and AA_RE.match(seq) is not None


def ec_levels(ec: str) -> Tuple[str, str]:
    ec = s(ec)
    if not ec:
        return "", ""
    p = ec.split(".")
    ec3 = ".".join(p[:3]) if len(p) >= 3 else ec
    ec4 = ".".join(p[:4]) if len(p) >= 4 else ec
    return ec3, ec4


def load_registry() -> Tuple[Dict[str, str], Dict[str, Tuple[str, str, str, str]], Dict[str, str]]:
    seq_by_up: Dict[str, str] = {}
    meta_by_up: Dict[str, Tuple[str, str, str, str]] = {}
    seq_by_regid: Dict[str, str] = {}

    with INPUT_REGISTRY.open("r", encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            seq = s(row.get("sequence"))
            if not is_sequence(seq):
                continue
            up = s(row.get("uniprot_primary")).upper()
            if up:
                seq_by_up.setdefault(up, seq)
                meta_by_up.setdefault(
                    up,
                    (
                        s(row.get("ecnumber_raw")),
                        s(row.get("ec_level3")),
                        s(row.get("ec_level4")),
                        s(row.get("sequence_source")) or "registry",
                    ),
                )
            regid = s(row.get("enzyme_registry_id"))
            if regid:
                seq_by_regid.setdefault(regid, seq)
    return seq_by_up, meta_by_up, seq_by_regid


def load_linkage_meta() -> Dict[Tuple[str, str], Dict[str, str]]:
    out: Dict[Tuple[str, str], Dict[str, str]] = {}
    with INPUT_LINKAGE.open("r", encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            reaction = s(row.get("reaction"))
            up = s(row.get("uniprot_id")).upper()
            if not reaction and not up:
                continue
            out[(reaction, up)] = {
                "ecnumber": s(row.get("ecnumber")),
                "reaction": reaction,
                "enzyme_registry_id": s(row.get("enzyme_registry_id")),
            }
    return out


def load_evidence_counts() -> Dict[Tuple[str, str, str], int]:
    counts: Dict[Tuple[str, str, str], int] = {}
    with INPUT_EVIDENCE.open("r", encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            k = (s(row.get("substrate_smiles")), s(row.get("enzyme")), s(row.get("product_smiles")))
            if not all(k):
                continue
            counts[k] = counts.get(k, 0) + 1
    return counts


def map_quality(evidence_count: int) -> Tuple[str, str]:
    if evidence_count >= 3:
        return "4.5", "high_quality"
    if evidence_count == 2:
        return "3.5", "medium_quality"
    return "2.5", "low_quality"


def is_cofactor(row: Dict[str, str]) -> bool:
    sub = s(row.get("substrate_smiles"))
    prod = s(row.get("product_smiles"))
    if sub in COFACTOR_SMILES or prod in COFACTOR_SMILES:
        return True
    text = " ".join([
        s(row.get("reaction")),
        s(row.get("source_role")),
    ]).lower()
    return any(tok in text for tok in COFACTOR_TOKENS)


def run():
    seq_by_up, meta_by_up, seq_by_regid = load_registry()
    linkage_meta = load_linkage_meta()
    evidence_counts = load_evidence_counts()

    report = {
        "input_rows": 0,
        "final_rows": 0,
        "filtered_missing_sequence": 0,
        "filtered_missing_smiles": 0,
        "filtered_cofactor": 0,
        "deduplicated": 0,
        "quality_distribution": {
            "high_quality": 0,
            "medium_quality": 0,
            "low_quality": 0,
        },
    }

    seen: Set[Tuple[str, str, str]] = set()
    rows_out: List[Dict[str, str]] = []

    with INPUT_PRIMARY.open("r", encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for i, row in enumerate(r, start=1):
            report["input_rows"] += 1

            substrate = s(row.get("substrate_smiles"))
            product = s(row.get("product_smiles"))
            if not substrate or not product or substrate == product:
                report["filtered_missing_smiles"] += 1
                continue

            up = s(row.get("uniprot_primary")).upper() or s(row.get("resolved_uniprot")).upper()
            reaction_id = s(row.get("reaction_id_raw"))
            reaction_text = s(row.get("reaction")) or reaction_id

            enzyme_seq = s(row.get("enzyme"))
            sequence_source = s(row.get("sequence_source")) or "local"

            if not is_sequence(enzyme_seq):
                regid = s(row.get("enzyme_registry_id"))
                if regid and regid in seq_by_regid:
                    enzyme_seq = seq_by_regid[regid]
                    sequence_source = "registry"
                elif up and up in seq_by_up:
                    enzyme_seq = seq_by_up[up]
                    sequence_source = "registry"

            if not is_sequence(enzyme_seq):
                report["filtered_missing_sequence"] += 1
                continue

            ec = s(row.get("ecnumber"))
            ec3 = s(row.get("ec_level3"))
            ec4 = s(row.get("ec_level4"))

            if (not ec or not ec3 or not ec4) and up and up in meta_by_up:
                m_ec, m_ec3, m_ec4, m_src = meta_by_up[up]
                ec = ec or m_ec
                ec3 = ec3 or m_ec3
                ec4 = ec4 or m_ec4
                if sequence_source == "registry":
                    sequence_source = "registry"

            lk = linkage_meta.get((reaction_text, up))
            if lk:
                ec = ec or s(lk.get("ecnumber"))

            if not ec3 or not ec4:
                x3, x4 = ec_levels(ec)
                ec3 = ec3 or x3
                ec4 = ec4 or x4

            out_row = {
                "source_origin": "sabio",
                "source_dataset": "sabio",
                "source_role": "primary",
                "has_sequence": "True",
                "ecnumber": ec,
                "ec_level3": ec3,
                "ec_level4": ec4,
                "substrate_smiles": substrate,
                "product_smiles": product,
                "candidate_sites": "[]",
                "true_site": "-1",
                "n_candidates": "0",
                "enzyme": enzyme_seq,
                "reaction": reaction_text,
                "uniprot_primary": up,
                "sequence_source": sequence_source,
                "structure_index": "-1",
                "reaction_id": reaction_id,
                "quality_score": "2.5",
                "quality_bucket": "low_quality",
            }

            if is_cofactor(out_row):
                report["filtered_cofactor"] += 1
                continue

            strict_key = (substrate, enzyme_seq, product)
            if strict_key in seen:
                report["deduplicated"] += 1
                continue
            seen.add(strict_key)

            ev = evidence_counts.get(strict_key, 1)
            q_score, q_bucket = map_quality(ev)
            out_row["quality_score"] = q_score
            out_row["quality_bucket"] = q_bucket
            report["quality_distribution"][q_bucket] += 1

            rows_out.append(out_row)

    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FINAL_COLUMNS)
        w.writeheader()
        for row in rows_out:
            w.writerow({c: row.get(c, "") for c in FINAL_COLUMNS})

    report["final_rows"] = len(rows_out)
    OUT_REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    run()
