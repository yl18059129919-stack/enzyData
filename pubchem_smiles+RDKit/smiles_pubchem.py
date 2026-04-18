import time
from typing import Optional

import requests


def query_pubchem_smiles(name: str) -> Optional[str]:
    try:
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
            f"{requests.utils.quote(name)}/property/CanonicalSMILES/JSON"
        )
        time.sleep(0.1)
        r = requests.get(url, timeout=5)

        if r.status_code != 200:
            return None

        data = r.json()
        return data["PropertyTable"]["Properties"][0]["CanonicalSMILES"]
    except Exception:
        return None
