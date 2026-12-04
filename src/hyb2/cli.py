"""CLI skeleton reserved for the top-level `hyb2` mega-orchestrator port.

Flags here mirror bin/hyb2's getopts string ("i:d:o:v:m:h:a:b:q:x:y:l:j:e:r:")

+ the hy2_fold args specifically cplfold customisation

"""


import argparse
import sys
import yaml
import logging

from hyb2.tools.config import CPL_DEFAULTS
from hyb2.mapping.bowtie2_map import MAPPING_DEFAULTS
from hyb2.tools.config import str2bool
from hyb2.folding.comrades_fold import normalize_arg


def build_parser() -> argparse.ArgumentParser:
    # add_help=False because the legacy bin/hyb2 getopts string uses -h for
    # max-hits-per-sequence, not help; --help still works via the explicit
    # long-only alias added below.
    parser = argparse.ArgumentParser(
        prog="hyb2",
        description="Python port of the HYB2 RNA proximity-ligation pipeline (in progress).",
        add_help=False,
    )
    parser.add_argument("--help", action="help", help="Show this help message and exit")
    parser.add_argument("-V", "--verbose", action="store_true", help="show detailed stage output")
    parser.add_argument("--config", default=None, metavar="RUN.YML", help="YAML config of args, CLI flags override it")
    parser.add_argument("-i", "--input", dest="input", metavar="INPUT", help="Input fastq/SAM/hyb file")
    parser.add_argument("-d", "--reference", dest="reference", metavar="FASTA", help="Reference fasta used for mapping")
    parser.add_argument("-o", "--output-id", dest="output_id", metavar="OUTPUT_ID", help="Output ID")
    parser.add_argument("-v", "--blast-threshold", dest="blast_threshold", type=float, default=0.1, help="BLAST threshold (default=0.1)")
    parser.add_argument("-m", "--max-overlap", dest="max_overlap", type=int, default=4, help="Maximum overlap (default=4)")
    parser.add_argument("-h", "--max-hits", dest="max_hits", type=int, default=10, help="Maximum hits per sequence (default=10)")
    parser.add_argument("-a", "--gene-1", dest="gene_1", metavar="GENE_ID", help="Gene ID of interest")
    parser.add_argument("-b", "--gene-2", dest="gene_2", metavar="GENE_ID", help="Second gene ID of interest")
    parser.add_argument("-q", "--heatmap-quantile", dest="heatmap_quantile", type=float, default=0.95, help="Heatmap upper quantile (default=0.95)")
    parser.add_argument("-x", "--x-start", dest="x_start", type=int, help="Start coordinate of 1st strand/gene")
    parser.add_argument("-y", "--y-start", dest="y_start", type=int, help="Start coordinate of 2nd strand/gene")
    parser.add_argument("-l", "--length", dest="length", type=int, help="Length of fragments")
    parser.add_argument("-j", "--varna-jar", dest="varna_jar", metavar="VARNAcmd.jar", help="Path to VARNAcmd.jar")
    parser.add_argument(
        "-e", "--calc-energy", # for the add_dG_hyb2_2 port
        dest="calc_energy",
        type=str2bool,
        default=False,
        metavar="BOOL",
        help="Calculate folding energy: true on, false off (default=false)",
    ) 
    
    parser.add_argument(
        "-r", "--fold-backend",
        dest="fold_backend",
        default="cplfold",
        choices=["cplfold", "vienna", "mfold", "1"],
        help="folding backend: cplfold (default), vienna, mfold; 1 = vienna (legacy alias)"
    )
    parser.add_argument("-0", "--interactive", dest="interactive", type=str2bool, default=False, metavar="BOOL", help="launch the interactive VARNA GUI (default false)")
    parser.add_argument("--reproducible", action="store_true", help="deterministic run-to-run output (adds bowtie2 --reorder)")

    parser.add_argument("--adapter", dest="adapter", default=MAPPING_DEFAULTS["adapter"], help="3' adapter trimmed with cutadapt before mapping; 'none' to skip (default %(default)s)")
    parser.add_argument("--min-length", dest="min_length", type=int, default=MAPPING_DEFAULTS["min_length"], help="minimum read length after trimming (default %(default)s)")
    parser.add_argument("--seed-length", dest="seed_length", type=int, default=MAPPING_DEFAULTS["seed_length"], help="bowtie2 seed length -L (default %(default)s; legacy 16)")
    parser.add_argument("--score-min", dest="score_min", default=MAPPING_DEFAULTS["score_min"], help="bowtie2 --score-min (default %(default)s; legacy L,18,0)")
    parser.add_argument("--bowtie2-args", dest="bowtie2_args", default=None, metavar="'ARGS'", help="extra bowtie2 arguments, quoted, appended to the command")

    parser.add_argument("--arm-fold", dest="arm_fold", choices=["duplex", "cofold"], default="duplex", help="how each chimera's two arms are paired to count supported base pairs: duplex (RNAduplex, default) or cofold (RNAcofold, the previous method)")
    parser.add_argument("--support-matrix", dest="support_matrix", default=None, metavar="BASEPAIR_SCORES.txt", help="reuse a pre-built support matrix instead of rebuilding it")

    parser.add_argument("--alpha", dest="alpha", type=float, default=CPL_DEFAULTS["alpha"], help="cplfold bonus weight (default: 1 for sat, 0.5 for log, 0.03 for raw)")
    parser.add_argument("--beta", dest="beta", type=float, default=CPL_DEFAULTS["beta"], help="cplfold bonus weight")
    parser.add_argument("--normalize", dest="normalize", type=normalize_arg, default=CPL_DEFAULTS["normalize"], help="cplfold chimera bonus: sat (default) = 3.6*count/(count+q) kcal/mol with q from the whole RNA; sat:Q sets q; log = log(count+1); raw = count")
    parser.add_argument("--beam-size", dest="beam_size", type=int, default=CPL_DEFAULTS["beam_size"], help="cplfold beam size")
    parser.add_argument("--energy-delta", dest="energy_delta", type=float, default=CPL_DEFAULTS["energy_delta"], help="cplfold energy delta")
    parser.add_argument("--max-phase1", dest="max_phase1", type=int, default=CPL_DEFAULTS["max_phase1"], help="cplfold max phase 1")
    parser.add_argument("--max-phase2", dest="max_phase2", type=int, default=CPL_DEFAULTS["max_phase2"], help="cplfold max phase 2")
    parser.add_argument("--allow-pseudoknot", dest="allow_pseudoknot", type=str2bool, default=CPL_DEFAULTS["allow_pseudoknot"], metavar="BOOL", help="cplfold pseudoknot search; slow on long RNAs (default false)")
    parser.add_argument("--energy-model", dest="energy_model", choices=["DP09", "DP03", "CC06", "CC09", "RE"], default=CPL_DEFAULTS["energy_model"], help="cplfold energy model")
    parser.add_argument("--support", dest="support", choices=["cofold", "coverage", "gaussian"], default=CPL_DEFAULTS["support"], help="cplfold support matrix: cofold (default), coverage, gaussian")

    return parser

from hyb2.tools.logsetup import configure_logging
from hyb2.tools.configfile import parse_with_config
from hyb2.tools.tmp import ensure_offtmp_tmpdir

def main(argv: list[str] | None = None) -> int:

    argv = sys.argv[1:] if argv is None else argv

    ensure_offtmp_tmpdir()

    from hyb2.folding.hyb2_fold import main as fold_main
    from hyb2.compare.hyb2_compare import main as compare_main
    from hyb2.coverage.hyb2_coverage import main as coverage_main

    subcommands = {
        "fold": fold_main,
        "compare": compare_main,
        "coverage": coverage_main
    }

    if argv and argv[0] in subcommands:
        return subcommands[argv[0]](argv[1:])

    args = parse_with_config(build_parser(), argv)

    configure_logging(args.verbose)

    from hyb2 import hyb2

    if args.input is None:
        return hyb2.print_help()

    hyb2.run(args.input, args.reference, args.output_id,
             hmax=args.max_hits, blast_threshold=args.blast_threshold, max_overlap=args.max_overlap,
             gene_1=args.gene_1, gene_2=args.gene_2, limit=args.heatmap_quantile,
             x_coord=args.x_start, y_coord=args.y_start, length=args.length,
             varna=args.varna_jar, fold=args.fold_backend,
             interactive=args.interactive,
             reproducible=args.reproducible, support_matrix=args.support_matrix,
             alpha=args.alpha, beta=args.beta, normalize=args.normalize,
             beam_size=args.beam_size, energy_delta=args.energy_delta,
             max_phase1=args.max_phase1, max_phase2=args.max_phase2,
             allow_pseudoknot=args.allow_pseudoknot, energy_model=args.energy_model,
             support=args.support,
             adapter=None if str(args.adapter).lower() in ("none", "") else args.adapter,
             min_length=args.min_length, seed_length=args.seed_length,
             score_min=args.score_min, bowtie2_args=args.bowtie2_args,
             calc_energy=args.calc_energy, arm_fold=args.arm_fold)

    return 0


if __name__ == "__main__":
    sys.exit(main())
