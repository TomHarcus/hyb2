"""Pairing the two arms of each chimera: the source of all chimera support in hyb2.

Each chimera's two arms are folded together and the base pairs formed between them are
counted ("i j count", i < j, gene coordinates); these counts are the support for CPLfold's
bonus, the Vienna/mfold constraints, Cij and the VARNA colours.

  duplex (default) : RNAduplex - only base pairs between the two arms. Fast (one call per
                     batch, no .ct conversion) and also gives the interaction energy written
                     to column 3 by --calc-energy, so one run serves both.
  cofold           : RNAcofold - folds the two arms as one complex, so structure within an
                     arm can compete with the interaction; pairs within an arm are then
                     discarded (ct2bps_2). The previous default and the legacy method; it
                     can choose a different register for the same chimeras, which matters
                     most for the constraint-based Vienna and mfold folds.

Records are (bit1, bit2) FASTA pairs whose headers end in _<start>_<end>, the arm's gene
coordinates (as written by hyb2fasta_bits_allRNAs and whole_rna_support.chimera_arms).
"""

import concurrent.futures
import os
import subprocess

from hyb2.common.histogram import histogram

ARM_FOLDS = ("duplex", "cofold")
ARM_FOLD_DEFAULT = "duplex"


def _start(header):
    return int(header.rstrip("\n").rsplit("_", 2)[1])


def _workers(workers):
    if workers:
        return workers
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def run_duplex(bits, vienna_bin=None, workers=None):
    """RNAduplex on each (bit1, bit2) record pair, in order.

    Returns one (energy, pairs) per record: energy as text ("0.0" when the arms cannot
    pair), pairs = sorted (i, j) gene-coordinate tuples between the two arms."""
    exe = (vienna_bin.rstrip("/") + "/" if vienna_bin else "") + "RNAduplex"
    if not bits:
        return []

    def run(chunk):
        out = subprocess.run([exe], input="".join(r1 + r2 for r1, r2 in chunk),
                             capture_output=True, text=True, check=True).stdout
        lines = [l for l in out.splitlines() if l and not l.startswith(">")]
        if len(lines) != len(chunk):
            raise RuntimeError(f"RNAduplex returned {len(lines)} results for {len(chunk)} chimeras")
        results = []
        for (r1, r2), line in zip(chunk, lines):
            structure, rest = line.split(None, 1)
            e = float(rest.rsplit("(", 1)[1].rstrip(") \t"))
            if e >= 99999 or "(" not in structure:
                results.append(("0.0", []))
                continue
            left, right = structure.split("&")
            span1, span2 = rest.split(":")[:2]
            i0 = int(span1.split(",")[0])
            k0 = int(span2.split(",")[0])
            s1, s2 = _start(r1.split("\n", 1)[0]), _start(r2.split("\n", 1)[0])
            opens = [s1 + i0 - 1 + x for x, c in enumerate(left) if c == "("]
            closes = [s2 + k0 - 1 + x for x, c in enumerate(right) if c == ")"]
            pairs = [tuple(sorted(p)) for p in zip(opens, reversed(closes))]
            results.append((f"{e:.1f}", pairs))
        return results

    n = _workers(workers)
    size = max(1, -(-len(bits) // n))
    chunks = [bits[i:i + size] for i in range(0, len(bits), size)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        return [r for part in ex.map(run, chunks) for r in part]


def count_lines(pair_lists):
    """'i\\tj\\tcount' rows (most supported first) from per-chimera pair lists."""
    return list(histogram(f"{i}\t{j}\n" for pairs in pair_lists for i, j in pairs))


def cofold_pairs(bits, workdir, name, vienna_bin=None):
    """RNAcofold on each record pair; returns per-chimera pair lists (intra-arm pairs dropped)."""
    from hyb2.folding.whole_rna_support import ct_records, fold_arms
    from hyb2.folding.ct2bps_2 import ct2bps_2

    if not bits:
        return []
    records = list(ct_records(fold_arms(bits, workdir, name, vienna_bin)))
    if len(records) != len(bits):
        raise RuntimeError(f"RNAcofold returned {len(records)} structures for {len(bits)} chimeras")
    return [[tuple(map(int, l.split())) for l in ct2bps_2(rec)] for rec in records]


def arm_pairs(bits, method, workdir, name, vienna_bin=None):
    """Per-chimera arm-to-arm base pairs by the chosen method."""
    if method == "duplex":
        return [pairs for _, pairs in run_duplex(bits, vienna_bin)]
    if method == "cofold":
        return cofold_pairs(bits, workdir, name, vienna_bin)
    raise ValueError(f"unknown arm fold method: {method} (expected one of {ARM_FOLDS})")
