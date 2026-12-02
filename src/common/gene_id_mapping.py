"""Map OSD-457's ENSMUSG gene IDs to mouse gene symbols via mygene.info.

Needed because the frozen pathway programs (src/pathway_programs.py) are
defined by human gene symbol (Enrichr/MSigDB convention), while the count
matrix is indexed by mouse Ensembl ID. Matching goes ENSMUSG -> mouse
symbol -> uppercased for comparison against the human symbol -- a
capitalize-only ortholog approximation (mouse symbols are conventionally
the human symbol with only the first letter capitalized), not a curated
ortholog table. Good enough for a program-level (not single-gene) score;
revisit with a real ortholog map (e.g. HCOP) if a headline finding hinges
on genes this approximation might mismatch.

Cached to data/processed/ensmusg_to_symbol.csv so repeated Phase 1 runs
don't re-hit mygene.info for the same ~57k IDs.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd
import requests

CACHE_PATH = Path("data/processed/ensmusg_to_symbol.csv")
BATCH_SIZE = 1000


def build_mapping(ensembl_ids: list[str]) -> pd.DataFrame:
    """Batch-query mygene.info for ENSMUSG -> symbol. Returns columns [ensembl_id, symbol]."""
    rows = []
    for i in range(0, len(ensembl_ids), BATCH_SIZE):
        chunk = ensembl_ids[i : i + BATCH_SIZE]
        resp = requests.post(
            "https://mygene.info/v3/query",
            data={"q": ",".join(chunk), "scopes": "ensembl.gene", "fields": "symbol", "species": "mouse"},
            timeout=60,
        )
        resp.raise_for_status()
        for hit in resp.json():
            if "symbol" in hit:
                rows.append({"ensembl_id": hit["query"], "symbol": hit["symbol"]})
        print(f"  mapped {min(i + BATCH_SIZE, len(ensembl_ids))}/{len(ensembl_ids)}")
    df = pd.DataFrame(rows).drop_duplicates("ensembl_id")
    return df


def get_mapping(ensembl_ids: list[str], use_cache: bool = True) -> pd.DataFrame:
    if use_cache and CACHE_PATH.exists():
        cached = pd.read_csv(CACHE_PATH)
        if set(ensembl_ids) <= set(cached["ensembl_id"]):
            return cached
    mapping = build_mapping(ensembl_ids)
    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    mapping.to_csv(CACHE_PATH, index=False)
    return mapping
