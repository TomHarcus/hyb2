""" Port of hyb2_fold

create input hyb and fasta files for long-range comradesFold (intramolecular) / folding between 2 independent RNA strands (intermolecular)
generates RNA secondary structure of short- and long-range intramolecular- and intermolecular interactions and homodimers

"""

import os, shutil, re, glob, math, argparse, sys

from hyb2.tools.config import VARNA_JAR, CPL_DEFAULTS

import logging
from hyb2.tools.logsetup import is_quiet

log = logging.getLogger(__name__)

def run(in_hyb, GENE_1, GENE_2, FASTA_1, x_coord, y_coord, length, VARNA, interactive, 
        FOLD, vienna_bin=None, support_matrix=None, alpha=CPL_DEFAULTS["alpha"], beta=CPL_DEFAULTS["beta"], 
        normalize=CPL_DEFAULTS["normalize"], beam_size=CPL_DEFAULTS["beam_size"],
        energy_delta=CPL_DEFAULTS["energy_delta"], max_phase1=CPL_DEFAULTS["max_phase1"], 
        max_phase2=CPL_DEFAULTS["max_phase2"], allow_pseudoknot=CPL_DEFAULTS["allow_pseudoknot"],
        energy_model=CPL_DEFAULTS["energy_model"], support=CPL_DEFAULTS["support"], arm_fold="duplex"):

    if FOLD is None:
        FOLD = "cplfold"

    fold = {1: "vienna", "1": "vienna"}.get(FOLD, FOLD)
    if fold not in ("cplfold", "vienna", "mfold"):
        raise ValueError(f"unknown folding backend: {FOLD} (expected cplfold, vienna or mfold)")

    if fold == "cplfold" and normalize == "sat":
        # scale the saturating chimera bonus by the whole RNA (pairs the arms of all its
        # chimeras once; the counts are saved next to the .hyb file and reused)
        from hyb2.folding.whole_rna_support import whole_rna_q
        q = whole_rna_q(in_hyb, FASTA_1, GENE_1, GENE_2, arm_fold=arm_fold, vienna_bin=vienna_bin)
        normalize = f"sat:{q:.6g}"

    if VARNA is None:
        VARNA = VARNA_JAR

    fasta_1 = FASTA_1

    # no fast_2 in legacy 
    fasta_2 = None

    try:
        shutil.copy(fasta_1, "./")
    except shutil.SameFileError:
        pass

    if fasta_2:
        shutil.copy(fasta_2, "./")
    else:
        fasta_2 = fasta_1

    fasta_1 = os.path.basename(fasta_1)
    fasta_2 = os.path.basename(fasta_2)

    if GENE_2 is not None and y_coord is None:
        raise ValueError("-b/--gene-2 requires -y/--y-start")

    if GENE_2 is None and y_coord is not None and (x_coord > y_coord):
        raise ValueError("Intramolecular Folding x_coord must be lower than y_coord")

    # short range intramolecular folding
    if y_coord is None and GENE_2 is None:
        X1 = x_coord
        X2 = x_coord + length - 1
        out_file = in_hyb.replace(".hyb", f"_{GENE_1}_{X1}-{X2}.hyb")
        out_fasta = f"{GENE_1}_{X1}-{X2}.fasta"
        span = length

        _transform(in_hyb, out_file, GENE_1, x_coord, X1, X2, GENE_2=None, y_coord=None, Y1=None, Y2=None, length=None)
        _fasta_extraction(fasta_1, GENE_1, X1, length, out_fasta)
        _fold(out_file, out_fasta, span, fold, vienna_bin, support_matrix, alpha, beta, normalize, beam_size, energy_delta, max_phase1, max_phase2, allow_pseudoknot, energy_model, support, arm_fold)
        _postfold(in_hyb, out_file, out_fasta, span, x_coord, y_coord, length,
              VARNA, interactive)


    # long range intramolecular folding
    elif GENE_2 is None:
        X1 = x_coord
        X2 = x_coord + length - 1
        Y1 = y_coord
        Y2 = y_coord + length - 1
        out_file = in_hyb.replace(".hyb", f"_{GENE_1}_{X1}-{X2}_{Y1}-{Y2}.hyb")
        out_fasta = f"{GENE_1}_{X1}-{X2}_{Y1}-{Y2}.fasta"
        span = length + length + 100

        _transform_two_region(in_hyb, out_file, GENE_1, x_coord, y_coord, X1, X2, Y1, Y2, length, homodimer=False)
        _fasta_extraction_two_region(fasta_1, GENE_1, X1, Y1, length, out_fasta, GENE_2=None)
        _fold(out_file, out_fasta, span, fold, vienna_bin, support_matrix, alpha, beta, normalize, beam_size, energy_delta, max_phase1, max_phase2, allow_pseudoknot, energy_model, support, arm_fold)
        _postfold(in_hyb, out_file, out_fasta, span, x_coord, y_coord, length,
                  VARNA, interactive)

    # homodimer folding
    elif GENE_1 == GENE_2:
        X1 = x_coord
        X2 = x_coord + length - 1
        Y1 = y_coord
        Y2 = y_coord + length - 1
        out_file = in_hyb.replace(".hyb", f"_{GENE_1}_{X1}-{X2}_homodimer.hyb")
        out_fasta = f"{GENE_1}_{X1}-{X2}_homodimer.fasta"
        span = length + length + 100

        _transform_two_region(in_hyb, out_file, GENE_1, x_coord, y_coord, X1, X2, Y1, Y2, length, homodimer=True)
        _fasta_extraction_two_region(fasta_1, GENE_1, X1, Y1, length, out_fasta, GENE_2=None)
        _fold(out_file, out_fasta, span, fold, vienna_bin, support_matrix, alpha, beta, normalize, beam_size, energy_delta, max_phase1, max_phase2, allow_pseudoknot, energy_model, support, arm_fold)
        _postfold(in_hyb, out_file, out_fasta, span, x_coord, y_coord, length,
                    VARNA, interactive)

    # intermolecular folding
    else:
        X1 = x_coord
        X2 = x_coord + length - 1
        Y1 = y_coord
        Y2 = y_coord + length - 1
        out_file = in_hyb.replace(".hyb", f"_{GENE_1}-{X1}-{X2}_{GENE_2}-{Y1}-{Y2}.hyb")
        out_fasta = f"{GENE_1}-{X1}-{X2}_{GENE_2}-{Y1}-{Y2}.fasta"
        span = length + length + 100

        _transform(in_hyb, out_file, GENE_1, x_coord, X1, X2, GENE_2, y_coord, Y1, Y2, length)
        _fasta_extraction_two_region(fasta_1, GENE_1, X1, Y1, length, out_fasta, GENE_2)
        _fold(out_file, out_fasta, span, fold, vienna_bin, support_matrix, alpha, beta, normalize, beam_size, energy_delta, max_phase1, max_phase2, allow_pseudoknot, energy_model, support, arm_fold)
        _postfold(in_hyb, out_file, out_fasta, span, x_coord, y_coord, length,
                    VARNA, interactive)

    


def _transform(in_hyb, out_file, GENE_1, x_coord, X1, X2, GENE_2, y_coord, Y1, Y2, length):

    with open(in_hyb) as fin, open(out_file, "w") as fout:
        if GENE_2 is None:
            for line in fin:
                c = line.rstrip("\n").split("\t")

                if (re.search(GENE_1, c[3]) and re.search(GENE_1, c[9])
                    and int(c[6]) >= X1 and int(c[7]) <= X2
                    and int(c[12]) >= X1 and int(c[13]) <= X2):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - x_coord + 1),
                        str(int(c[7]) - x_coord + 1),
                        c[8], c[9], c[10],
                        c[11],
                        str(int(c[12]) - x_coord + 1),
                        str(int(c[13]) - x_coord + 1)
                    ]

                    fout.write("\t".join(out) + "\n")

        else:
            for line in fin:
                c = line.rstrip("\n").split("\t")

                if (re.search(GENE_1, c[3]) and int(c[6]) >= X1 
                    and int(c[7]) <= X2 and re.search(GENE_2, c[9]) 
                    and int(c[12]) >= Y1 and int(c[13]) <= Y2):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - x_coord + 1),
                        str(int(c[7]) - x_coord + 1),
                        c[8], c[3], c[10],
                        c[11],
                        str(int(c[12]) - y_coord + length + 101),
                        str(int(c[13]) - y_coord + length + 101)
                    ]

                    fout.write("\t".join(out) + "\n")

                if (re.search(GENE_1, c[9]) and int(c[12]) >= X1 
                    and int(c[13]) <= X2 and re.search(GENE_2, c[3]) 
                    and int(c[6]) >= Y1 and int(c[7]) <= Y2):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[9], c[4], c[5],
                        str(int(c[6]) - y_coord + length + 101),
                        str(int(c[7]) - y_coord + length + 101),
                        c[8], c[9], c[10],
                        c[11],
                        str(int(c[12]) - x_coord + 1),
                        str(int(c[13]) - x_coord + 1)
                    ]

                    fout.write("\t".join(out) + "\n")


def _transform_two_region(in_hyb, out_file, GENE, x_coord, y_coord, X1, X2, Y1, Y2, length, homodimer):

    with open(in_hyb) as fin, open(out_file, "w") as fout:

        if not homodimer:
            for line in fin:
                c = line.rstrip("\n").split("\t")

                if (re.search(GENE, c[3]) and re.search(GENE, c[9])
                    and int(c[6]) >= X1 and int(c[7]) <= X2
                    and int(c[12]) >= Y1 and int(c[13]) <= Y2):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - x_coord + 1),
                        str(int(c[7]) - x_coord + 1),
                        c[8], c[9], c[10],
                        c[11],
                        str(int(c[12]) - y_coord + length + 101),
                        str(int(c[13]) - y_coord + length + 101)
                    ]

                    fout.write("\t".join(out) + "\n")

                if (re.search(GENE, c[3]) and re.search(GENE, c[9])
                    and int(c[12]) >= X1 and int(c[13]) <= X2
                    and int(c[6]) >= Y1 and int(c[7]) <= Y2):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - y_coord + length + 101),
                        str(int(c[7]) - y_coord + length + 101),
                        c[8], c[9], c[10], 
                        c[11],
                        str(int(c[12]) - x_coord + 1),
                        str(int(c[13]) - x_coord + 1)
                    ]

                    fout.write("\t".join(out) + "\n")

        else:
            for line in fin:
                c = line.rstrip("\n").split("\t")

                if (int(c[6]) >= X1 and int(c[7]) <= X2
                    and int(c[12]) >= Y1 and int(c[13]) <= Y2
                    and int(c[15]) >=5):

                    # column 12 is copied from the input (the legacy awk printed a literal "12")
                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - x_coord + 1),
                        str(int(c[7]) - x_coord + 1),
                        c[8], c[9], c[10],
                        c[11],
                        str(int(c[12]) - y_coord + length + 101),
                        str(int(c[13]) - y_coord + length + 101)
                    ]

                    fout.write("\t".join(out) + "\n")

                # column 12 is copied from the input (the legacy awk printed a literal "12")
                if (int(c[12]) >= X1 and int(c[13]) <= X2
                    and int(c[6]) >= Y1 and int(c[7]) <= Y2
                    and int(c[15]) >=5):

                    out = [
                        c[0], c[1], c[2], c[3], c[4], c[5],
                        str(int(c[6]) - y_coord + length + 101),
                        str(int(c[7]) - y_coord + length + 101),
                        c[8], c[9], c[10], 
                        c[11],
                        str(int(c[12]) - x_coord + 1),
                        str(int(c[13]) - x_coord + 1),
                    ]

                    fout.write("\t".join(out) + "\n")
                

                
def _fasta_extraction(fasta, GENE, X1, length, out_fasta):
    
    records, cur = {}, None

    for l in open(fasta).read().splitlines():
        if l.startswith(">"):
            cur = l
            records[cur] = ""

        elif cur is not None:
            records[cur] += l.strip()
    
    header, seq = next((h, s) for h, s in records.items() if GENE in h)
    name = header.split()[0]
    fragment = seq[X1 - 1: X1 - 1 + length]

    with open(out_fasta, "w") as f:
        f.write(f"{name}\n{fragment}\n")

def _fragment(fasta, gene, start, length):

    records, cur = {}, None

    for l in open(fasta).read().splitlines():
        if l.startswith(">"):
            cur = l
            records[cur] = ""

        elif cur is not None:
            records[cur] += l.strip()

    header, seq = next((h, s) for h, s in records.items() if gene in h)
    name = header.split()[0]
    fragment = seq[start - 1: start - 1 + length]

    return name, fragment

def _fasta_extraction_two_region(fasta, GENE_1, X1, Y1, length, out_fasta, GENE_2):

    # seperate the two regions
    padding = "A"*50 + "T"*50

    name, seqX = _fragment(fasta, GENE_1, X1, length)

    if GENE_2 is None:
        _, seqY = _fragment(fasta, GENE_1, Y1, length)

    else:
        _, seqY = _fragment(fasta, GENE_2, Y1, length)

    with open(out_fasta, "w") as f:
        f.write(f"{name}\n{seqX}{padding}{seqY}\n")

def _fold(out_file, out_fasta, span, fold, vienna_bin, support_matrix, alpha, beta, normalize, beam_size, energy_delta, max_phase1, max_phase2, allow_pseudoknot, energy_model, support, arm_fold="duplex"):
    
    from hyb2.folding import comrades_fold

    comrades_make_constraints.run(out_file, out_fasta, 1, span,
                                  fold=fold, vienna_bin=vienna_bin, support_matrix=support_matrix,
                                  arm_fold=arm_fold)
    
    if fold == "cplfold":
        bp_scores = out_file.replace(".hyb", ".basepair_scores.txt")

        comrades_fold.run("unused", out_fasta, fold="cplfold",
                          basepair_scores=bp_scores, begin=1, end=span,
                          vienna_bin=vienna_bin, alpha=alpha, beta=beta,
                          normalize=normalize, beam_size=beam_size,
                          energy_delta=energy_delta, max_phase1=max_phase1,
                          max_phase2=max_phase2, allow_pseudoknot=allow_pseudoknot, energy_model=energy_model,
                          support=support, support_hyb=out_file)
        
    else:
        constraints = out_file.replace(".hyb", f".1-{span}_folding_constraints.txt")

        comrades_fold.run(constraints, out_fasta, fold=fold, vienna_bin=vienna_bin)

  
def _postfold(in_hyb, out_file, out_fasta, span, x_coord, y_coord, length, VARNA, interactive):
    
    coords = out_file.replace(".hyb", "_structure_coordinates.txt")
    cts = sorted(glob.glob(out_fasta.replace(".fasta", "") + "*.ct"))

    with open(coords, "w") as f:
        for ct in cts:
            f.write(f"{ct}\t0\t{span}\t{span}\n")

    bp_scores = out_file.replace(".hyb", ".basepair_scores.txt")

    from hyb2.folding.bp_score import bp_score

    log.debug("Calculating basepair scores...")

    with open(coords) as c:
        bp_score(c, bp_scores, in_hyb)

    scores = sorted(glob.glob(in_hyb.replace(".hyb", "") + "__"
                              + out_fasta.replace(".fasta", "") + "*VARNA_scores.txt"))
    
    ranked = sorted(scores,
                    key=lambda fn: sum(float(x) for x in open(fn) if x.strip()),
                    reverse=True)

    
    name = ranked[0]
    vname = name.split("__", 1)[1]

    cij = sum(float(x) for x in open(name) if x.strip())

    vienna_top = vname.replace(".VARNA_scores.txt", ".vienna")

    energy = open(vienna_top).read().rstrip().rsplit("(", 1)[-1].rstrip(")")
    log.info(f"Folded structure: Delta G = {energy} kcal/mol")
    log.info(f"Chimeric support score (COMRADES/Cij) = {cij:g}")

    log.debug(f"Open {vienna_top} in VARNA for more customization options")

    log2 = name.replace("_scores.txt", "_log2scores.txt")
    log.debug(f"Load {log2} as colour coding score in VARNA")

    # legacy: awk '{print log($1+1)/log(2)}' | sed 's/-inf/0/g;s/^-.*/0/g'
    # awk prints with OFMT = %.6g; sed zeroes -inf / negatives.
    with open(name) as fin, open(log2, "w") as fout:
        for x in fin:
            v = math.log2(float(x) + 1) if x.strip() else 0.0
            val = 0.0 if v < 0 else v
            fout.write(f"{val:.6g}\n")

    ct_top = vname.replace(".VARNA_scores.txt", ".ct")
    from hyb2.folding.plot_VARNA import plot_VARNA

    if VARNA:
        log.debug("Plotting RNA secondary structure...")
    else:
        log.debug("Use option -j to plot RNA secondary structure")

    plot_VARNA(ct_top, log2, VARNA, x_coord=x_coord, y_coord=y_coord,
               length=length, interactive=interactive)

    # legacy: [ -f ${IN_FILE/hyb/}${vname/.VARNA_scores.txt/_plot.svg} ] || interactive
    svg = in_hyb.replace("hyb", "", 1) + vname.replace(".VARNA_scores.txt", "_plot.svg")
    if os.path.isfile(svg) or interactive:
        log.debug("Plotting Concluded")
    else:
        log.debug("Error! Something went wrong.")

    folding_constraints = out_file.replace(".hyb", f".1-{span}_folding_constraints.txt")
    log.debug("Randomized parallel RNA folding to fold RNA 1000 times using computer cluster:")
    log.debug(f"qsub comradesFold2 -c {folding_constraints} -i {out_fasta} -s 1")
    log.debug(f"and assign scores to each basepair using: comradesScore -i {bp_scores} -f {out_fasta}")

from hyb2.tools.config import str2bool

from hyb2.folding.comrades_fold import normalize_arg

def build_parser() -> argparse.ArgumentParser:
    # getopts "i:a:b:d:x:y:l:j:0:r:" in the legacy bin/hyb2_fold
    p = argparse.ArgumentParser(
        prog="hyb2 fold",
        description="fold an RNA fragment / interaction and render it with VARNA",
        add_help=False,
    )

    p.add_argument("--help", action="help", help="Show this help message and exit")
    p.add_argument("-V", "--verbose", action="store_true", help="show detailed output")
    p.add_argument("--config", default=None, metavar="RUN.YML", help="YAML config of args, CLI flags override it")
    p.add_argument("-i", "--input", dest="input", required=True, metavar="INPUT.HYB", help="Input HYB (required)")
    p.add_argument("-a", "--gene-1", dest="gene_1", required=True, metavar="GENE_1", help="gene of interest / first strand (required)")
    p.add_argument("-b", "--gene-2", dest="gene_2", default=None, metavar="GENE_2", help="second gene (intermolecular folding)")
    p.add_argument("-d", "--reference", dest="reference", required=True, metavar="REFERENCE.FASTA", help="reference FASTA (required)")
    p.add_argument("-x", "--x-start", dest="x_start", type=int, required=True, help="start coordinate of the first fragment")
    p.add_argument("-y", "--y-start", dest="y_start", type=int, default=None, help="start coordinate of the second fragment (long-range / homodimer / intermolecular)")
    p.add_argument("-l", "--length", dest="length", type=int, required=True, help="fragment length")
    p.add_argument("-j", "--varna-jar", dest="varna_jar", default=None, metavar="VARNA.JAR", help="path to the VARNA jar (default: config.VARNA_JAR)")
    p.add_argument("-0", "--interactive", dest="interactive", type=str2bool, default=False, metavar="BOOL", help="launch the interactive VARNA GUI (default false)")
    p.add_argument("--arm-fold", dest="arm_fold", choices=["duplex", "cofold"], default="duplex", help="how each chimera's two arms are paired to count supported base pairs: duplex (RNAduplex, default) or cofold (RNAcofold, the previous method)")
    p.add_argument("--support-matrix", dest="support_matrix", default=None, metavar="BASEPAIR_SCORES.txt", help="reuse a pre-built support matrix instead of rebuilding it")
    p.add_argument("-r", "--fold-backend", dest="fold_backend", default="cplfold", choices=["cplfold", "vienna", "mfold", "1"], help="folding backend: cplfold (default), vienna (RNAfold with chimera constraints), mfold (mfold 3.6 with chimera constraints); 1 = vienna (legacy alias)")
    p.add_argument("--alpha", dest="alpha", type=float, default=CPL_DEFAULTS["alpha"], help="cplfold bonus weight (default: 1 for sat, 0.5 for log, 0.03 for raw)")
    p.add_argument("--beta", dest="beta", type=float, default=CPL_DEFAULTS["beta"], help="cplfold bonus weight")
    p.add_argument("--normalize", dest="normalize", type=normalize_arg, default=CPL_DEFAULTS["normalize"], help="cplfold chimera bonus: sat (default) = 3.6*count/(count+q) kcal/mol with q from the whole RNA; sat:Q sets q; log = log(count+1); raw = count")
    p.add_argument("--beam-size", dest="beam_size", type=int, default=CPL_DEFAULTS["beam_size"], help="cplfold beam size")
    p.add_argument("--energy-delta", dest="energy_delta", type=float, default=CPL_DEFAULTS["energy_delta"], help="cplfold energy delta")
    p.add_argument("--max-phase1", dest="max_phase1", type=int, default=CPL_DEFAULTS["max_phase1"], help="cplfold max phase 1")
    p.add_argument("--max-phase2", dest="max_phase2", type=int, default=CPL_DEFAULTS["max_phase2"], help="cplfold max phase 2")
    p.add_argument("--allow-pseudoknot", dest="allow_pseudoknot", type=str2bool, default=CPL_DEFAULTS["allow_pseudoknot"], metavar="BOOL", help="cplfold pseudoknot search; slow on long RNAs (default false)")
    p.add_argument("--energy-model", dest="energy_model", choices=["DP09", "DP03", "CC06", "CC09", "RE"], default=CPL_DEFAULTS["energy_model"], help="cplfold energy model")
    p.add_argument("--support", dest="support", choices=["cofold", "coverage", "gaussian"], default=CPL_DEFAULTS["support"], help="cplfold support matrix from chimeras: cofold (pairs predicted by cofolding the arms; default), coverage (all pairs spanned by the arms), gaussian (IRIS model)")

    return p

from hyb2.folding import comrades_make_constraints
from hyb2.tools.logsetup import configure_logging
from hyb2.tools.configfile import parse_with_config
def main(argv: list[str] | None = None) -> int:

    args = parse_with_config(build_parser(), argv)

    configure_logging(args.verbose)
    run(
        args.input,
        args.gene_1,
        args.gene_2,
        args.reference,
        args.x_start,
        args.y_start,
        args.length,
        args.varna_jar,
        args.interactive,
        args.fold_backend,
        support_matrix=args.support_matrix,
        alpha=args.alpha,
        beta=args.beta,
        normalize=args.normalize,
        beam_size=args.beam_size,
        energy_delta=args.energy_delta,
        max_phase1=args.max_phase1,
        max_phase2=args.max_phase2,
        allow_pseudoknot=args.allow_pseudoknot,
        energy_model=args.energy_model,
        support=args.support,
        arm_fold=args.arm_fold
    )

    return 0


if __name__ == "__main__":
    sys.exit(main())


