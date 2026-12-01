"""Variant filter shared by the FinnGen and BioBank Japan downloads (`workflow/01_download/09_finngen.py`,
`workflow/01_download/10_biobank_japan.py`): keep only pLoF variants and variants in coding exons +-2 bp, with the same
annotation as the other replication cohorts (`replication_tests.VariantAnnotation`)."""
import numpy as np

from rcarriers.replication_tests import VariantAnnotation


def variant_mask(build="hg38"):
    """pLoF positions and merged coding intervals (same annotation as `05_replication/01_independent_cohorts.py`)."""
    ann = VariantAnnotation(gene_symbols=False)
    lof_pos = {}
    for ch, pos, _, _ in ann.lof_dict(build):
        lof_pos.setdefault(ch, set()).add(pos)
    cds = {}
    for ch, (v, _) in ann.cds[build].items():
        iv = sorted((s, e) for s, e, _ in v)
        st, en = [], []
        for s, e in iv:
            if st and s <= en[-1]:
                en[-1] = max(en[-1], e)
            else:
                st.append(s)
                en.append(e)
        cds[ch] = (np.array(st), np.array(en))
    return {ch: np.array(sorted(p)) for ch, p in lof_pos.items()}, cds


def keep_rows(chunk, LOF, CDS):
    """Boolean mask of variants in a coding interval or at a pLoF position."""
    keep = np.zeros(len(chunk), bool)
    pos = chunk.pos.to_numpy(np.int64)
    for c, ix in chunk.groupby("ch").indices.items():
        if c in CDS:
            st, en = CDS[c]
            j = np.searchsorted(st, pos[ix], side="left") - 1
            keep[ix] |= (j >= 0) & (pos[ix] <= en[np.clip(j, 0, None)])
        if c in LOF:
            keep[ix] |= np.isin(pos[ix], LOF[c])
    return keep
