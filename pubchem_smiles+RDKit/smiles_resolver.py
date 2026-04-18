import json
from pathlib import Path
from typing import Optional

from smiles_cache_db import SmilesCache
from smiles_normalizer import normalize_name
from smiles_pubchem import query_pubchem_smiles
from smiles_standardize import canonicalize_smiles


CACHE_DIR = Path("smiles_cache")
CACHE_JSON = CACHE_DIR / "smiles_cache.json"
FAIL_JSON = CACHE_DIR / "smiles_cache_fail.json"

CACHE_DIR.mkdir(parents=True, exist_ok=True)


def _load_json(path: Path) -> dict:
    if path.exists():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return {}
    return {}


def _save_json(path: Path, data: dict):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")


cache = SmilesCache(str(CACHE_DIR / "smiles_cache.db"))
json_cache = _load_json(CACHE_JSON)
json_fail = _load_json(FAIL_JSON)


def resolve_smiles(name: str) -> Optional[str]:
    norm = normalize_name(name)
    if not norm:
        return None

    if norm in json_cache:
        return json_cache[norm]
    if norm in json_fail:
        return None

    cached = cache.get(norm)
    if cached:
        smiles, status = cached
        if status == "success":
            if smiles:
                json_cache[norm] = smiles
                _save_json(CACHE_JSON, json_cache)
            return smiles
        return None

    smiles = query_pubchem_smiles(norm)

    if not smiles:
        cache.set(norm, None, "fail", "pubchem")
        json_fail[norm] = "pubchem"
        _save_json(FAIL_JSON, json_fail)
        return None

    smiles = canonicalize_smiles(smiles)

    if not smiles:
        cache.set(norm, None, "fail", "rdkit")
        json_fail[norm] = "rdkit"
        _save_json(FAIL_JSON, json_fail)
        return None

    cache.set(norm, smiles, "success", "pubchem")
    json_cache[norm] = smiles
    _save_json(CACHE_JSON, json_cache)
    return smiles
