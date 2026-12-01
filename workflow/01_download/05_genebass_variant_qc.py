"""Download the Genebass variant QC table (per variant: allele count and frequency, homozygote count, consequence, LOFTEE
class, filters) for the genes analysed in this study.

Why: the gene QC of Genebass reports a cumulative allele frequency (CAF) over all variants of a burden set, including common
variants. The burden tests themselves include only variants with minor allele frequency < 1 % (SAIGE-GENE
maxMAFforGroupTest = 0.01; Karczewski et al. 2022). Carrier numbers derived from the gene-QC CAF are therefore too high for
genes with a common variant of the same annotation (e.g. AMPD1 p.Gln12Ter, CTU2 splice/frameshift artefacts in a
low-complexity region). `02_gene_sets/03_rare_variant_carriers.py` recomputes carrier numbers from the rare variants only and counts homozygotes.
Added for the AJHG revision.

API: https://main.genebass.org/api/gene/<gene_id>/variant-qc (public, used by the Genebass browser).
Genes: all protein-coding genes with an autosomal recessive OMIM disease and no dominant or X-linked one (as in `03_organ_matched_test/01_gene_trait_matrix.py`
and 31), all genes of the 2023 Nosology of genetic skeletal disorders, and the GH/IGF-1 axis reference genes (`10_skeletal_example/10_leg_length_and_igf1.py`).
Stored per gene: coding and splice variants with allele count > 0 (intronic and UTR variants are dropped).

Output: config.DATA_DIR / genebass_variant_qc / <gene_id>.tsv.gz (existing files are skipped).
Usage:  python workflow/01_download/05_genebass_variant_qc.py [SHARD K]
        Optional SHARD K: only genes with index % K == SHARD, processed from the end of the list, so that a few
        downloads can run in parallel. Files are written atomically (temporary file, then rename).
"""
import gzip
import json
import sys
import time
import urllib.request

import pandas as pd

from rcarriers import config

API = "https://main.genebass.org/api"
OUT = config.DATA_DIR / "genebass_variant_qc"
OUT.mkdir(parents=True, exist_ok=True)
KEEP_CONSEQUENCES = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost",
                     "stop_lost", "missense_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
                     "synonymous_variant", "stop_retained_variant", "splice_region_variant", "incomplete_terminal_codon_variant"}
GH_IGF_AXIS = ["IGF1R", "PAPPA", "IRS1", "GHSR", "GHRH", "IGF2BP2", "IGFALS", "GHR", "STAT5B", "PAPPA2", "IGF1"]


def get(url):
    """GET a JSON document (gzip-compressed or plain), with up to four attempts."""
    req = urllib.request.Request(url, headers={"Accept-Encoding": "gzip", "User-Agent": "research-script"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                b = r.read()
            try:
                b = gzip.decompress(b)
            except OSError:
                pass
            return json.loads(b)
        except Exception as e:  # noqa: BLE001
            print(" retry", attempt, url, e, file=sys.stderr, flush=True)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(url)


A = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t")
recessive = A.protein_coding & (((A.hpo_ar == 1) & (A.hpo_ad != 1) & (A.hpo_xl != 1)) | (A.set == "AR_nos"))
genes = sorted(set(A[recessive | A.nos_class.notna() | A.symbol.isin(GH_IGF_AXIS)].gene_id))
print(f"Genes to fetch: {len(genes)}", flush=True)
if len(sys.argv) == 3:
    shard, k = int(sys.argv[1]), int(sys.argv[2])
    genes = [g for i, g in enumerate(genes) if i % k == shard][::-1]
    print(f"Shard {shard} of {k}: {len(genes)} genes, from the end of the list", flush=True)

n_new = 0
for i, g in enumerate(genes):
    f = OUT / f"{g}.tsv.gz"
    if f.exists():
        continue
    rows = []
    for v in get(f"{API}/gene/{g}/variant-qc"):
        if v.get("gene_id") != g or not (v.get("allele_count") or 0) > 0 or v.get("consequence") not in KEEP_CONSEQUENCES:
            continue
        rf = v.get("region_flag") or {}
        rows.append(dict(variant_id=v["variant_id"], consequence=v["consequence"], lof=v.get("lof"),
                         allele_count=v["allele_count"], allele_number=v["allele_number"],
                         allele_frequency=v["allele_frequency"], homozygote_count=v.get("homozygote_count"),
                         filters="|".join(v.get("filters") or []), lcr=rf.get("lcr"), segdup=rf.get("segdup"),
                         fail_interval_qc=rf.get("fail_interval_qc"), outside_capture_region=rf.get("outside_capture_region")))
    pd.DataFrame(rows, columns=["variant_id", "consequence", "lof", "allele_count", "allele_number", "allele_frequency",
                                "homozygote_count", "filters", "lcr", "segdup", "fail_interval_qc",
                                "outside_capture_region"]).to_csv(f.with_suffix(".part"), sep="\t", index=False,
                                                                  compression="gzip")
    f.with_suffix(".part").replace(f)    # atomic: the .tsv.gz file exists only when complete
    n_new += 1
    if n_new % 100 == 0:
        print(f"{i + 1}/{len(genes)}", flush=True)
    time.sleep(0.5)
print(f"done; new files: {n_new}", flush=True)
