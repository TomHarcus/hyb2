"""Library sizes for hyb2 compare: how many reads each dataset has for the focal RNA.

DESeq2's own size factors (median of ratios over contact-map cells) normalise each
dataset to the same overall contact level, which cancels a global loss or gain of
contacts between conditions - often the main effect. hyb2 compare therefore normalises
each dataset by the reads mapped to the focal RNA (-a):

  * from the dataset's SAM file (<name>.sam next to <name>.hyb, as written by hyb2):
    distinct reads with at least one alignment to the RNA, chimeric and single alike.
    Each read ID counts once and the read count in the ID is ignored, as in the contact
    counts tested by DESeq2.
  * if any dataset has no SAM file (hyb2 was given .hyb files only), all datasets use
    the number of distinct chimeras with at least one arm on the RNA instead, so that
    every dataset is measured the same way.
"""

import logging
import os

log = logging.getLogger(__name__)


def sam_reads_on_gene(sam_path, gene):
    """Distinct reads (IDs) with at least one alignment to `gene`."""
    seen = set()
    with open(sam_path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.split("\t", 3)
            if len(c) < 3 or c[2] != gene or int(c[1]) & 4:
                continue
            seen.add(c[0])
    return len(seen)


def hyb_chimeras_on_gene(hyb_path, gene):
    """Distinct chimeras with at least one arm on `gene`."""
    n = 0
    with open(hyb_path) as f:
        for line in f:
            c = line.split("\t", 10)
            if len(c) > 9 and (c[3] == gene or c[9] == gene):
                n += 1
    return n


def sam_path_for(hyb_path):
    return (hyb_path[:-4] if hyb_path.endswith(".hyb") else hyb_path) + ".sam"


def library_sizes(hyb_paths, gene):
    """Per-dataset library size for `gene`, and a description of where it came from."""
    sams = [sam_path_for(h) for h in hyb_paths]
    if all(os.path.isfile(s) for s in sams):
        sizes = [sam_reads_on_gene(s, gene) for s in sams]
        source = f"reads mapped to {gene} (SAM files)"
    else:
        missing = [s for s in sams if not os.path.isfile(s)]
        log.info(f"no SAM file for {len(missing)} of {len(sams)} datasets (e.g. {missing[0]}): "
                 f"normalising by chimeras of {gene} in the .hyb files instead")
        sizes = [hyb_chimeras_on_gene(h, gene) for h in hyb_paths]
        source = f"chimeras with an arm on {gene} (.hyb files)"
    for h, s in zip(hyb_paths, sizes):
        if s <= 0:
            raise ValueError(f"no reads for {gene} in {h}: cannot normalise")
    return sizes, source
