"""--calc-energy: chimera folding energies (port of the legacy add_dG step).

Column 3 of the .hyb file gets the energy of the interaction between each chimera's two
arms, from RNAduplex (intermolecular base pairs only, as the legacy UNAFold hybrid-min
values were close to). Arms that cannot pair get 0.0. The legacy ViennaRNA mode wrote
RNAcofold energies instead, which also include structure within each arm and are on
average several kcal/mol stronger.

For the RNA(s) about to be folded, the whole-RNA chimera support is saved as well (see
whole_rna_support), so hyb2 fold does not have to pair them again. With the default
--arm-fold duplex it comes from the same RNAduplex run; with cofold, RNAcofold is run
on those chimeras too.
"""

import logging
import os

from hyb2.folding.arm_fold import cofold_pairs, run_duplex
from hyb2.folding.whole_rna_support import chimera_arms, read_sequences, support_path, write_support, _wanted

log = logging.getLogger(__name__)


def add_energy(hyb_in, ref_fasta, hyb_out, genes=(), *, arm_fold="duplex", vienna_bin=None):
    """Write hyb_out = hyb_in with column 3 set to each chimera's RNAduplex energy.

    genes: (gene_1, gene_2 or None) specs whose whole-RNA support files are written
    alongside hyb_out. With arm_fold "duplex" (default) they come from the same RNAduplex
    run; with "cofold" those chimeras are also cofolded with RNAcofold.
    """
    seqs = read_sequences(ref_fasta)
    with open(hyb_in) as f:
        lines = f.readlines()

    arms = list(chimera_arms(lines, seqs))
    log.info(f"calculating interaction energy of {len(arms)} chimeras (RNAduplex)")
    results = run_duplex([(r1, r2) for _, r1, r2 in arms], vienna_bin)
    energy_of = {k: e for (k, _, _), (e, _) in zip(arms, results)}

    tmp = hyb_out + ".tmp"
    with open(tmp, "w") as out:
        for k, line in enumerate(lines):
            if k in energy_of:
                c = line.rstrip("\n").split("\t")
                c[2] = energy_of[k]
                line = "\t".join(c) + "\n"
            out.write(line)
    os.replace(tmp, hyb_out)

    if not genes:
        return hyb_out

    wanted = [(k, r1, r2) for k, r1, r2 in arms
              if any(_wanted(lines[k].rstrip("\n").split("\t"), g1, g2) for g1, g2 in genes)]
    if arm_fold == "duplex":
        pairs = {k: p for (k, _, _), (_, p) in zip(arms, results)}
    else:
        log.info(f"cofolding {len(wanted)} chimeras of the RNA(s) to be folded (RNAcofold)")
        found = cofold_pairs([(r1, r2) for _, r1, r2 in wanted],
                             os.path.dirname(os.path.abspath(hyb_out)),
                             os.path.basename(hyb_out)[:-4] + ".support", vienna_bin)
        pairs = {k: p for (k, _, _), p in zip(wanted, found)}

    for gene_1, gene_2 in genes:
        picked = [pairs[k] for k, _, _ in wanted if _wanted(lines[k].rstrip("\n").split("\t"), gene_1, gene_2)]
        path = write_support(picked, support_path(hyb_out, gene_1, gene_2, arm_fold))
        log.info(f"saved whole-RNA chimera support for {gene_1}{'' if gene_2 in (None, gene_1) else ' with ' + gene_2}: {path}")
    return hyb_out


def duplex_energies(bits, vienna_bin=None, workers=None):
    """RNAduplex interaction energy (kcal/mol, as text) per (bit1, bit2) record pair."""
    return [e for e, _ in run_duplex(bits, vienna_bin, workers)]
