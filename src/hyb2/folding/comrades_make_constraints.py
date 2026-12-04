""" Port of comradesMakeConstraints_2

Pairs each chimeric read's two arm sequences (RNAduplex by default, or RNAcofold; see
arm_fold), tallies basepair frequencies across all chimeras in a given reference window, and outputs the top-N most frequent basepairs as folding 
constraints for that region

legacy=True reproduces the legacy scripts exactly (used by the parity tests). The default
(legacy=False) applies three fixes: base pairs are counted once regardless of which arm
was sequenced first, intra-arm cofold pairs are ignored (see ct2bps_2), and weak pairs
are trimmed from the ends of merged helices (trim_fraction, see bp2hyb). Identical
constraints are written once.

"""

import argparse, subprocess, sys, os, shutil
from hyb2.common.fasta2tab import fasta_to_tab
from hyb2.folding.hyb2fasta_bits_allRNAs import hyb2fasta_bits_allRNAs
from hyb2.folding.ct2bps_2 import ct2bps_2
from hyb2.common.histogram import histogram
from hyb2.folding.bp2hyb import bp2hyb
from hyb2.folding.arm_fold import ARM_FOLD_DEFAULT, count_lines, run_duplex
from hyb2.folding.hyb2constraints import hyb2constraints
from hyb2.tools import config
from hyb2.tools.ui import spinner
import logging
import concurrent.futures

log = logging.getLogger(__name__)

TRIM_FRACTION = 0.05


def run(in_hyb, ref_fasta, begin, end, *, num_constraints=75, fold="vienna",
        vienna_bin=None, support_matrix=None, legacy=False, trim_fraction=TRIM_FRACTION,
        arm_fold=ARM_FOLD_DEFAULT):

    if legacy:
        trim_fraction = 0.0

    ref_bare = ref_fasta.rsplit(".", 1)[0]
    ref_tab = ref_bare + ".tab"
    ref_frag = f"{ref_bare}_{begin}-{end}.fasta"
    bit1 = in_hyb.replace(".hyb", ".bit_1.fasta")
    bit2 = in_hyb.replace(".hyb", ".bit_2.fasta")
    ct = f"{bit1}-{os.path.basename(bit2)}.ct"
    bp_scores = in_hyb.replace(".hyb", ".basepair_scores.txt")
    frag_scr = in_hyb.replace(".hyb", ".fragment_scores.txt")
    ranked = in_hyb.replace(".hyb", "") + f".{begin}-{end}_ranked_interactions.txt"
    constr = ranked.replace("ranked_interactions.txt", "folding_constraints.txt")

    log.debug(f"Input hybrids file: {in_hyb}")
    log.debug(f"Reference fasta file: {ref_fasta}")
    log.debug(f"Fragment start coordinate: {begin}")
    log.debug(f"Fragment end coordinate: {end}")


    with open(ref_fasta) as fin, open(ref_tab, "w") as fout:
        fout.write(fasta_to_tab(fin.read()))

    with open(ref_tab) as fin, open(ref_frag, "w") as fout:
        for line in fin:
            elements = line.rstrip("\n").split("\t")
            seq = elements[1][begin - 1:end]

            fout.write(f">{elements[0]}\n{seq}\n")


    if support_matrix is None:

        with open(ref_tab) as tab, open(in_hyb) as hyb, open(bit1, "w") as o1, open(bit2, "w") as o2:
            for bit1_rec, bit2_rec in hyb2fasta_bits_allRNAs(tab, hyb):
                o1.write(bit1_rec)
                o2.write(bit2_rec)

        if fold not in ("vienna", "cplfold", "mfold"):
            raise ValueError(f"unknown folder: {fold}")

        with spinner("building support matrix "):
            # the chimera arms are paired by RNAduplex (default) or RNAcofold (see arm_fold);
            # the legacy scripts used RNAcofold
            if arm_fold == "cofold" or legacy:
                _fold_vienna(bit1, bit2, ct, vienna_bin)
                with open(ct) as fin:
                    scores = histogram(ct2bps_2(fin.read(), legacy=legacy))
            elif arm_fold == "duplex":
                with open(bit1) as f1, open(bit2) as f2:
                    l1, l2 = f1.read().splitlines(keepends=True), f2.read().splitlines(keepends=True)
                bits = [(l1[i] + l1[i + 1], l2[i] + l2[i + 1]) for i in range(0, len(l1) - 1, 2)]
                scores = count_lines(p for _, p in run_duplex(bits, vienna_bin))
            else:
                raise ValueError(f"unknown arm fold method: {arm_fold}")

        with open(bp_scores, "w") as fout:
            fout.writelines(scores)

    else:
        if not (os.path.isfile(support_matrix) and os.path.getsize(support_matrix) > 0):
            raise FileNotFoundError(f"support matrix not found or empty : {support_matrix}")
        log.info(f"reusing support matrix: {support_matrix}")
        if os.path.abspath(support_matrix) != os.path.abspath(bp_scores):
            shutil.copyfile(support_matrix, bp_scores)

    with open(bp_scores) as fin, open(frag_scr, "w") as fout:
        printed = 0
        for line in fin:
            if printed > 1000:
                break

            elements = line.rstrip("\n").split("\t")

            if begin <= int(elements[0]) <= end and begin <= int(elements[1]) <= end:
                fout.write(line)
                printed += 1

    with open(frag_scr) as fin, open(ranked, "w") as fout:
        fout.writelines(bp2hyb(fin, trim_fraction=trim_fraction))

    with open(ranked) as fin, open(constr, "w") as fout:
        written = set()
        for output in hyb2constraints(fin):
            if len(written) >= num_constraints:
                break

            elements = output.rstrip("\n").split("\t")
            elements[1] = str(int(elements[1]) - (begin - 1))
            elements[2] = str(int(elements[2]) - (begin - 1))

            line = "\t".join(elements) + "\n"
            if not legacy and line in written:
                continue
            written.add(line)
            fout.write(line)
        

    return constr


def _fold_vienna(bit1, bit2, ct, vienna_bin, workers=None):
    b = (vienna_bin.rstrip("/") + "/") if vienna_bin else ""
    rnacofold = b + "RNAcofold"

    with open(bit1) as f1, open(bit2) as f2:
        pasted = "".join(a.rstrip("\n") + "&" + b2 for a, b2 in zip(f1, f2))

    lines = pasted.splitlines(keepends=True)
    records = ["".join(lines[i:i + 2]) for i in range(0, len(lines), 2)]

    if workers is None:
        try:
            workers = len(os.sched_getaffinity(0))
        except AttributeError:
            workers = os.cpu_count() or 1

    def _fold_chunk(chunk, attempts=3):
        # RNAcofold occasionally crashes (SIGSEGV) when several copies run at once,
        # seen with the x86_64 build under Rosetta on Apple Silicon. Its output is
        # deterministic, so a crashed chunk is simply re-run.
        for attempt in range(1, attempts + 1):
            proc = subprocess.run([rnacofold, "--noconv", "--noPS"],
                                  input=chunk, capture_output=True, text=True)
            if proc.returncode == 0:
                return proc.stdout
            if attempt < attempts:
                log.warning(f"RNAcofold exited with code {proc.returncode}; retrying ({attempt}/{attempts - 1})")
        raise subprocess.CalledProcessError(proc.returncode, proc.args, proc.stdout, proc.stderr)

    if workers <= 1 or len(records) < 2 * workers:
        cofold = _fold_chunk("".join(records))
    else:
        size = -(-len(records) // workers)

        chunks = ["".join(records[i:i + size]) for i in range(0, len(records), size)]

        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            cofold = "".join(ex.map(_fold_chunk, chunks))

    vienna = cofold.replace("&>", "-").replace("&", "")

    ctdata = subprocess.run([b + "b2ct"], input=vienna,
                            capture_output=True, text=True, check=True).stdout

    ctdata = ctdata.replace("ENERGY =", "dG =")

    with open(ct, "w") as fout:
        fout.write(ctdata)

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="comrades-make-constraints",
        description="create constraints",
        add_help=False
    )

    p.add_argument("--help", action="help", help="Show this help message and exit")
    p.add_argument("-i", dest="in_hyb", required=True, metavar="INPUT.HYB", help="Input HYB (required)")
    p.add_argument("-f", dest="ref_fasta", required=True, metavar="INPUT.FASTA", help="Input FASTA (required)")
    p.add_argument("-b", dest="begin", required=True, type=int, help="start coordinate")
    p.add_argument("-e", dest="end", required=True, type=int, help="end coordinate")
    p.add_argument("-n", dest="num_constraints", type=int, default=75, help="number of folding constraints (default=75)")
    p.add_argument("-r", dest="fold", type=str, default="vienna", help="folder to be used")
    p.add_argument("--arm-fold", dest="arm_fold", choices=["duplex", "cofold"], default="duplex", help="how each chimera's two arms are paired to count supported base pairs: duplex (RNAduplex, default) or cofold (RNAcofold, the previous method)")

    return p

def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    run(
        args.in_hyb,
        args.ref_fasta,
        begin=args.begin,
        end=args.end,
        num_constraints=args.num_constraints,
        fold=args.fold,
        arm_fold=args.arm_fold
    )

    return 0

if __name__ == "__main__":
    sys.exit(main())