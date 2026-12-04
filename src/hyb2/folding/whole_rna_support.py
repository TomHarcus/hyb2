"""Whole-RNA chimera support and the scale q of CPLfold's saturating bonus.

The saturating bonus (comrades_fold.support_matrix, normalize "sat:Q") gives a base pair
SAT_CAP * count / (count + Q) kcal/mol. Q is set from the whole RNA, not the window being
folded, so that the same evidence earns the same bonus in every window and a weakly
covered window is not inflated: Q = mean count of the L/3 best-supported base pairs,
where the counts come from pairing the two arms of every chimera of that RNA (as for the
window support; see arm_fold) and L is the RNA's length. For two different RNAs, the chimeras
between them are used and L is the length of the shorter RNA.

Pairing all chimeras of an abundant RNA can take minutes, so the counts are saved next to
the .hyb file (<hyb stem>.<gene>.whole_support.<duplex|cofold>.txt) and reused while the .hyb file is
unchanged. With --calc-energy the main pipeline writes these files during its energy step,
so hyb2 fold does not pair them again.
"""

import logging
import os

from hyb2.common.fasta2tab import fasta_to_tab

log = logging.getLogger(__name__)


def support_path(hyb_path, gene_1, gene_2=None, arm_fold="duplex"):
    stem = hyb_path[:-4] if hyb_path.endswith(".hyb") else hyb_path
    tag = gene_1 if gene_2 in (None, gene_1) else f"{gene_1}-{gene_2}"
    return f"{stem}.{tag}.whole_support.{arm_fold}.txt"


def _wanted(columns, gene_1, gene_2):
    a, b = columns[3], columns[9]
    if gene_2 in (None, gene_1):
        return a == gene_1 and b == gene_1
    return {a, b} == {gene_1, gene_2}


def chimera_arms(hyb_lines, seqs):
    """(index, bit1 record, bit2 record) for every usable chimera; index = line number."""
    for k, line in enumerate(hyb_lines):
        c = line.rstrip("\n").split("\t")
        if len(c) < 14:
            continue
        s1, e1, s2, e2 = int(c[6]), int(c[7]), int(c[12]), int(c[13])
        if e1 < s1 or e2 < s2 or c[3] not in seqs or c[9] not in seqs:
            continue
        n1 = f"{c[0]}_{c[3]}_{s1}_{e1}"
        n2 = f"{c[0]}_{c[9]}_{s2}_{e2}"
        yield k, f">{n1}\n{seqs[c[3]][s1 - 1:e1]}\n", f">{n2}\n{seqs[c[9]][s2 - 1:e2]}\n"


def ct_records(ct_text):
    """Split a multi-structure .ct into one text block per structure."""
    record = []
    for line in ct_text.splitlines(keepends=True):
        if "dG" in line and record:
            yield "".join(record)
            record = []
        record.append(line)
    if record:
        yield "".join(record)


def write_support(pair_lists, path):
    """Save 'i j count' rows tallied over per-chimera arm-to-arm pair lists."""
    from hyb2.folding.arm_fold import count_lines
    with open(path, "w") as f:
        f.writelines(count_lines(pair_lists))
    return path


def fold_arms(bits, workdir, name, vienna_bin=None):
    """Cofold chimera arms (list of (bit1, bit2) records); returns the .ct text."""
    from hyb2.folding.comrades_make_constraints import _fold_vienna

    b1 = os.path.join(workdir, f"{name}.bit_1.fasta")
    b2 = os.path.join(workdir, f"{name}.bit_2.fasta")
    ct = f"{b1}-{os.path.basename(b2)}.ct"
    with open(b1, "w") as f1, open(b2, "w") as f2:
        for r1, r2 in bits:
            f1.write(r1)
            f2.write(r2)
    _fold_vienna(b1, b2, ct, vienna_bin)
    text = open(ct).read()
    for p in (b1, b2, ct):
        os.remove(p)
    return text


def read_sequences(ref_fasta):
    with open(ref_fasta) as f:
        tab = fasta_to_tab(f.read())
    seqs = {}
    for line in tab.splitlines():
        c = line.split("\t")
        if len(c) >= 2:
            seqs[c[0]] = c[1]
    return seqs


def whole_rna_q(hyb_path, ref_fasta, gene_1, gene_2=None, *, arm_fold="duplex", vienna_bin=None):
    """q for the saturating bonus, building (or reusing) the whole-RNA support file."""
    from hyb2.folding.arm_fold import arm_pairs
    seqs = read_sequences(ref_fasta)
    path = support_path(hyb_path, gene_1, gene_2, arm_fold)

    if os.path.isfile(path) and os.path.getmtime(path) >= os.path.getmtime(hyb_path):
        log.info(f"reusing whole-RNA chimera support: {path}")
    else:
        with open(hyb_path) as f:
            lines = [l for l in f if _wanted(l.rstrip("\n").split("\t"), gene_1, gene_2)]
        log.info(f"pairing the arms of all {len(lines)} chimeras of "
                 f"{gene_1 if gene_2 in (None, gene_1) else gene_1 + ' with ' + gene_2} "
                 f"({'RNAduplex' if arm_fold == 'duplex' else 'RNAcofold'}) to scale the chimera bonus (saved for later runs)")
        bits = [(r1, r2) for _, r1, r2 in chimera_arms(lines, seqs)]
        write_support(arm_pairs(bits, arm_fold, os.path.dirname(os.path.abspath(path)),
                                os.path.basename(path)[:-4], vienna_bin), path)

    counts = sorted((int(l.split()[2]) for l in open(path) if l.strip()), reverse=True)
    length = len(seqs[gene_1]) if gene_2 in (None, gene_1) else min(len(seqs[gene_1]), len(seqs[gene_2]))
    top = counts[:max(1, length // 3)]
    q = sum(top) / len(top) if top else 1.0
    log.info(f"chimera bonus scale q = {q:.4g} (mean count of the {len(top)} best-supported base pairs, whole RNA)")
    return max(q, 1e-9)
