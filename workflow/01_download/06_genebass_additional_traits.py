"""Download the Genebass gene-burden results for the trait extension fixed in PRAEREG_revision.md (stage 22).

The 40 continuous traits and 4 ICD-10 first-occurrence diagnoses were selected by a rule applied to the Genebass phenotype
metadata before any association result was viewed; they are listed in data/revision_trait_selection.tsv
(config.REVISION_TRAITS). Same API and burden sets as `01_download/03_genebass_organ_traits.py` and `01_download/04_genebass_icd10_diagnoses.py` (pLoF, missense|LC, synonymous).

Outputs: continuous traits -> config.GENEBASS_DIR / genebass_<code>_<set>.tsv.gz;
         diagnoses         -> config.GENEBASS_ICD_DIR / <ICD-10 code>_<set>.tsv.gz.
Existing files are skipped.
Call: python workflow/01_download/06_genebass_additional_traits.py
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

from rcarriers import config

API = "https://main.genebass.org/api"
SETS = {"plof": "pLoF", "syn": "synonymous", "mislc": "missense|LC"}


def get(url):
    """GET a JSON document (gzip-compressed or plain), with up to five attempts."""
    req = urllib.request.Request(url, headers={"Accept-Encoding": "gzip", "User-Agent": "research-script"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                b = r.read()
            try:
                b = gzip.decompress(b)
            except OSError:
                pass
            return json.loads(b)
        except Exception as e:  # noqa: BLE001
            print(" retry", attempt, e, file=sys.stderr, flush=True)
            time.sleep(15 * (attempt + 1))
    raise RuntimeError(url)


S = pd.read_csv(config.REVISION_TRAITS, sep="\t")
config.GENEBASS_DIR.mkdir(parents=True, exist_ok=True)
config.GENEBASS_ICD_DIR.mkdir(parents=True, exist_ok=True)
for r in S.itertuples():
    for set_code, burden_set in SETS.items():
        if r.kind == "continuous":
            f = config.GENEBASS_DIR / f"genebass_{r.code}_{set_code}.tsv.gz"
        else:
            f = config.GENEBASS_ICD_DIR / f"{r.code}_{set_code}.tsv.gz"
        if f.exists():
            continue
        d = pd.DataFrame(get(f"{API}/analysis/{r.analysis_id}/gene-manhattan?burdenSet={urllib.parse.quote(burden_set, safe='')}"))
        d.to_csv(f, sep="\t", index=False)
        print(r.code, set_code, len(d), flush=True)
        time.sleep(2)
print("done")
