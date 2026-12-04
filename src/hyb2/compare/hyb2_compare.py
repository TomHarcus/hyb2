""" Port of hyb2_compare

"""

import argparse, sys
from hyb2.tools import config

def print_help():
    print("Usage:")
    print("To compare between datasets:")
    print("hyb2 compare -i <input.table> -o <output_ID>")
    print("input.table format:")
    print("output1.hyb\tOutput1.GENE.contact.txt\tcondition_one")
    print("output2.hyb\tOutput2.GENE.contact.txt\tcondition_one")
    print("output3.hyb\tOutput3.GENE.contact.txt\tcondition_two")
    print("output4.hyb\tOutput4.GENE.contact.txt\tcondition_two")
    print("You can prepare however many rows you like (at least 2 for each condition). The third column names the condition;")
    print("any two names work. log2FoldChange is the first-listed condition relative to the second.")
    print("Optional 4th column: reads mapped to the focal RNA in each dataset (all rows or none), used to normalise.")
    print("Without it, hyb2 counts reads mapped to the RNA in <name>.sam next to each <name>.hyb, or, if any SAM")
    print("file is missing, chimeras with an arm on the RNA in the .hyb files.\n")

    print("\t --verbose (-V) add if you want verbose mode on")
    print("\t --config input args in one yaml file")
    print("\t--input-table (-i)\tInput table You MANUALLY GENERATED")
    print("\t--output-id (-o)\tOut destination")
    print("\t--min-reads (-m)\tDESeq2 chimera count filtering threshold (default=2)")
    print("\t--range (-r)\tRange to define an interaction (default=100). 100nt from midpoint in both directions, meaning 200nt long for each defined interaction")
    print("\t--limit (-q)\tUpper limit for heatmap chimeric count (default=0.95)\n")
    print("\t--gene-id (-a)\tGene ID of interest")
    print("\t--reference (-d)\tFasta file used for mapping")
    print("\t--varna-jar (-j)\tDirectory of VARNAcmd.jar (default set when installing hyb2)")
    print("\t--folding (-0)\tFolding option: false to disable, true to activate automatic folding of enriched interactions (default=false)")

    print("")

    print("Run hyb2 without options for details about hyb2 and hyb2 coverage\n")
   
    print("Any other queries, email me at laujianyou@live.com")

    return 0

import subprocess, math, re, glob, contextlib
from pathlib import Path
from hyb2.compare.make_hybrid_annotation_table import make_hybrid_annotation_table
from hyb2.compare.DESeq_interaction_split_select import split_select
from hyb2.compare.similarity import similarity_contact
from hyb2.compare.library_size import library_sizes
from hyb2.tools.logsetup import is_quiet
from hyb2.tools import ui

import logging


log = logging.getLogger(__name__)


def _read_input_table(path):
    """Rows (hyb, contact, condition) and, if every row has a 4th column, the library
    sizes given there (reads for the focal RNA); otherwise None."""
    rows, sizes = [], []
    for n, line in enumerate(open(path), 1):
        f = line.split()
        if not f:
            continue
        if len(f) not in (3, 4):
            raise ValueError(f"{path} line {n}: expected 3 or 4 columns (hyb, contact, condition[, library size]), found {len(f)}")
        rows.append(tuple(f[:3]))
        sizes.append(f[3] if len(f) == 4 else None)
    if all(s is None for s in sizes):
        return rows, None
    if any(s is None for s in sizes):
        raise ValueError(f"{path}: library size (4th column) given for some datasets but not all")
    try:
        values = [int(float(s)) for s in sizes]
    except ValueError:
        raise ValueError(f"{path}: 4th column must be a number of reads")
    if any(v <= 0 for v in values):
        raise ValueError(f"{path}: library sizes must be positive")
    return rows, values


def _gene_from_names(rows):
    """Focal RNA from file names, <name>.hyb -> <name>.<GENE>.contact.txt (when -a is not given)."""
    genes = set()
    for hyb, contact, cond in rows:
        stem = hyb[:-4] if hyb.endswith(".hyb") else hyb
        if contact.startswith(stem + ".") and contact.endswith(".contact.txt"):
            genes.add(contact[len(stem) + 1:-len(".contact.txt")])
    if len(genes) != 1:
        raise ValueError("cannot tell the focal RNA from the file names: give it with -a/--gene-id")
    return genes.pop()


def _num(s):
    try: return float(s)
    except ValueError: return 0.0

def hyb2_compare(input_table, out, min_reads, interaction_range, LIMIT, GENE, FASTA, 
                 VARNA, FOLDING):

    quiet = is_quiet()

    rows, given_sizes = _read_input_table(input_table)

    for x, y, z in rows:
        
        name = y.replace(".contact.txt", "")

        lines = [l.rstrip("\n").split("\t") for l in open(y) if not l.startswith("#")]

        lines.sort(key=lambda c: _num(c[2]), reverse=True)

        content = "\n".join(f"{c[0]}_{c[1]}\t{name}={c[2]}" for c in lines) + "\n"
        Path(f"{name}.forTable.txt").write_text(content)

    fortable_files = [y.replace(".contact.txt", ".forTable.txt")
                        for (x, y, z) in rows]

    Path(f"{out}.forTable.list.txt").write_text("\n".join(fortable_files) + "\n")

    names = [y.replace(".contact.txt", "") for (x, y, z) in rows]
    header = ("#seq_ID\t" + "\t".join(names)).replace("-", "_")
    Path(f"{out}.table.txt").write_text(header + "\n")

    body = [r.replace("NA", "0") for r in make_hybrid_annotation_table(fortable_files).splitlines()[1:]]

    with open(f"{out}.table.txt", "a") as f:
        f.write("\n".join(body) + "\n")

    names_table = "\n".join(
        f"{y.replace('.contact.txt', '')}\t{z}".replace("-", "_")
        for (x, y, z) in rows
    ) + "\n"

    Path(f"{out}_names.table").write_text(names_table)

    value = [contact.replace(".contact.txt", "") for (hyb, contact, cond) in rows]

    # normalise each dataset by its reads for the focal RNA (see library_size)
    gene = GENE or _gene_from_names(rows)
    if given_sizes:
        sizes, source = given_sizes, "library sizes from the input table (4th column)"
    else:
        sizes, source = library_sizes([hyb for (hyb, contact, cond) in rows], gene)
    log.info(f"normalising by {source}: " + ", ".join(f"{n}={s}" for n, s in zip(value, sizes)))
    Path(f"{out}_libsizes.table").write_text(
        "".join(f"{n.replace('-', '_')}\t{s}\n" for n, s in zip(value, sizes)))

    conditions = list(dict.fromkeys(cond for (hyb, contact, cond) in rows))
    _differential_map(out, min_reads, interaction_range, LIMIT, value,
                      libsizes=f"{out}_libsizes.table", conditions=conditions)

    # similarity map -- independent of the differential/enrichment outputs, so it runs
    # after _differential_map (functionally-equivalent reorder from the legacy interleave).
    merged = "".join(open(y).read() for (x, y, z) in rows)
    Path(f"{out}.merge.txt").write_text(merged)

    # clean global-min per (x,y) key - deliberate deviation from the legacy awk
    # chain; see stages/similarity.py for why (needs Greg's sign-off + re-baseline).
    out_rows = similarity_contact(open(f"{out}.merge.txt").read().splitlines())

    # prepends header to top of file
    Path(f"{out}.contact.txt").write_text("x\ty\tcount\n" + "\n".join(out_rows) + "\n")

    with ui.spinner("generating similarity heatmap ") if quiet else contextlib.nullcontext():
        if not quiet:
            print("generating similarity heatmap")
        subprocess.run(["Rscript", config.rscript("similarity_heatmap.R"),
                        f"{out}.contact.txt", str(LIMIT)], stderr=subprocess.DEVNULL if quiet else None, check=True)

    # the two conditions in order of first appearance, as DESeq_run.R reads them: positive
    # log2FoldChange ("pos") = enriched in the first, "neg" = enriched in the second.
    # The legacy script required the literal names condition_one / condition_two here, so
    # with any other names nothing was folded.
    conditions = list(dict.fromkeys(cond for (hyb, contact, cond) in rows))
    condition_one_files = [hyb for (hyb, contact, cond) in rows if cond == conditions[0]]
    condition_two_files = [hyb for (hyb, contact, cond) in rows if len(conditions) > 1 and cond == conditions[1]]

    if FOLDING:
        _fold_enriched(condition_one_files, "pos", out, interaction_range, GENE, FASTA, VARNA)
        _fold_enriched(condition_two_files, "neg", out, interaction_range, GENE, FASTA, VARNA)
    else:
        print("Use options -0 to -9, and -j to plot RNA secondary structures for enriched interactions")

    print("Comparison Completed")


def _differential_map(out, min_reads, interaction_range, LIMIT, value, libsizes=None, conditions=None):
    """The DESeq differential pipeline shared by hyb2_compare and plot_differential_map:
    DESeq_run.R -> reformat -> significance filter -> padj heatmap ->
    differential_coverage_map.R -> split_select -> enrichment -> top-10 zoom. Assumes
    <out>.table.txt and <out>_names.table already exist (each caller builds those its own
    way - table-driven vs positional condition assignment). `value` is the list of
    contact-file stems handed to the zoom R script. Does NOT include the similarity map or
    the folding branch (both hyb2_compare-only)."""

    quiet = is_quiet()

    with ui.spinner("generating deseq tables ") if quiet else contextlib.nullcontext():
        if not quiet:
            print("generating deseq tables")
        subprocess.run(["Rscript", config.rscript("DESeq_run.R"),
                        f"{out}.table.txt", f"{out}_names.table",
                        str(min_reads)] + ([libsizes] if libsizes else []),
                        stderr=subprocess.DEVNULL if quiet else None,
                        check=True)

    deseq_output = []
    for line in open(f"DESeq_{out}.txx").read().splitlines()[1:]:
        line = line.replace('"', "")
        columns = line.split()
        deseq_output.append(f"{columns[0]}\tbaseMean={columns[1]};log2FoldChange={columns[2]};lfcSE={columns[3]};stat={columns[4]};pvalue={columns[5]};padj={columns[6]}")
    Path(f"{out}.tmp1").write_text("\n".join(deseq_output) + "\n")

    lines = open(f"{out}.table.txt").read().splitlines()
    val = lines[0].split("\t")[1:]
    transpose_output = []
    for line in lines[1:]:
        columns = line.split("\t")
        counts = columns[1:]
        transpose_output.append(columns[0] + "\t" + ";".join(f"{n}={c}" for n, c in zip(val, counts)))
    Path(f"{out}.tmp2").write_text("\n".join(transpose_output) + "\n")

    merged = make_hybrid_annotation_table([f"{out}.tmp2", f"{out}.tmp1"]).splitlines()
    header, data = merged[0], merged[1:]

    kept = []
    for row in data:
        columns = row.split("\t")
        if columns[-1] == "NA" or float(columns[-1]) >= 0.05:
            continue
        kept.append(row)
    kept.sort(key=lambda r: float(r.split("\t")[-1]))
    Path(f"DESeq_{out}_significant.txx").write_text("\n".join([header] + kept) + "\n")

    emitted = []
    # skip the header (splitlines()[1:]): the legacy runs it through the awk too, where
    # "log2FoldChange">"0" is a true STRING comparison so the header hits the >0 branch and
    # is then dropped by `awk 'NR>1'` - i.e. NR>1 removes the header, not a data row.
    for row in open(f"DESeq_{out}_significant.txx").read().splitlines()[1:]:
        cols = row.split()
        if float(cols[-5]) < 0:
            emitted.append(f"{cols[0]}\t{math.log(float(cols[-1]))/math.log(10):.6g}\t{cols[-5]}\t{cols[-1]}")
        elif float(cols[-5]) > 0:
            emitted.append(f"{cols[0]}\t{-1*math.log(float(cols[-1]))/math.log(10):f}\t{cols[-5]}\t{cols[-1]}")
    tail = [r.replace("_", "\t") for r in emitted]
    tail = ["x\ty\tlogpadj\tlog2FoldChange\tpadj"] + tail
    Path(f"DESeq_{out}_significant.padj_heatmap.txt").write_text("\n".join(tail) + "\n")

    # map of every tested cell, coloured by significance (as in published COMRADES
    # differential maps); the significant cells above still define the interactions
    all_cells = ["x\ty\tlogpadj\tlog2FoldChange\tpadj"]
    for line in open(f"DESeq_{out}.txx").read().splitlines()[1:]:
        c = line.replace('"', "").split()
        if len(c) < 7 or c[6] == "NA" or c[2] == "NA" or "_" not in c[0]:
            continue
        x, y = c[0].split("_", 1)
        if not (x.isdigit() and y.isdigit()):
            continue
        fc, padj = float(c[2]), max(float(c[6]), 1e-300)
        signed = -math.log10(padj) if fc > 0 else math.log10(padj)
        all_cells.append(f"{x}\t{y}\t{signed:.6g}\t{c[2]}\t{c[6]}")
    Path(f"DESeq_{out}.padj_map.txt").write_text("\n".join(all_cells) + "\n")

    cond1, cond2 = (conditions + ["condition 1", "condition 2"])[:2] if conditions else ("condition 1", "condition 2")
    with ui.spinner("generating differential coverage map ") if quiet else contextlib.nullcontext():
        if not quiet:
            print("generating differential coverage map")
        subprocess.run(["Rscript", config.rscript("differential_coverage_map.R"),
                        f"DESeq_{out}.padj_map.txt", f"DESeq_{out}.pdf", cond1, cond2],
                        stderr=subprocess.DEVNULL if quiet else None,
                        check=True)

    split_select(out, interaction_range)

    for sign in ("pos", "neg"):
        f = f"{out}_{interaction_range}range_{sign}_enrichment.txt"
        Path(f).write_text(
            Path(f).read_text().replace("0\t0\t0.0\t0.0", "x\ty\tlog2FoldChange\tpadj")
        )

    for sign in ("pos", "neg"):
        src = f"{out}_{interaction_range}range_{sign}_enrichment.txt"
        windows = []
        for row in Path(src).read_text().splitlines()[1:]:
            c = row.split("\t")
            x, y = int(c[0]), int(c[1])
            windows.append(f"{x-150}\t{x+150}\t{y-150}\t{y+150}\t{c[2]}\t{c[3]}")
        body = ["x1\tx2\ty1\ty2\tlog2FoldChange\tpadj"] + windows
        body = [re.sub(r"-.[0-9]+\t", "1\t", ln, count=1) for ln in body]
        body = [ln.replace("\t\t", "\t-") for ln in body]
        Path(f"{out}_{interaction_range}range_{sign}_enrichment.heatmap.txt").write_text(
            "\n".join(body) + "\n"
        )

    for sign in ("pos", "neg"):
        hm = f"{out}_{interaction_range}range_{sign}_enrichment.heatmap.txt"
        full_file = Path(hm).read_text().splitlines()[1:11]
        for row in ui.track(full_file, f"zoom CDMs ({sign}-enriched) ", total=len(full_file)):       # awk NR>1 && NR<12
            c = row.split("\t")
            subprocess.run(
                ["Rscript", config.rscript("contact_density_map_zoom.R"),
                 c[0], c[1], c[2], c[3], str(LIMIT), *value],
                 stderr=subprocess.DEVNULL if quiet else None,
                check=True,
            )


def _fold_enriched(condition_files, sign, out, rng, GENE, FASTA, VARNA):
    """Port of bin/hyb2_compare lines 137-141 (the FOLDING branch, one condition).
    Builds a <IN>.<sign>.hyb of GENE-GENE chimeras for each condition file, then folds
    the top-10 enriched interactions of every heatmap. NOTE (faithful legacy quirk): the
    fold loop uses `in_hyb` = the LAST condition file, exactly as the legacy $IN leaks out
    of the build loop above it."""

    quiet = is_quiet()
    in_hyb = None
    for src in condition_files:                                 
        filtered = []
        for path in glob.glob(src + "*"):                      
            for line in open(path):
                c = line.split("\t")
                if len(c) >= 10 and re.search(GENE, c[3]) and re.search(GENE, c[9]):
                    filtered.append(line.rstrip("\n"))
        in_hyb = src.replace("hyb", f"{sign}.hyb", 1)          
        Path(in_hyb).write_text("\n".join(filtered) + "\n")

    jobs = []
    for hm in glob.glob(f"{out}_{rng}*enrichment.heatmap.txt"):  
        lines = Path(hm).read_text().splitlines()
        for i, row in enumerate(lines):
            if not (1 < i + 1 < 12):                             
                continue
            c = row.split("\t")
            if int(c[0]) > int(c[2]):                           
                x1, y1 = int(c[2]), int(c[0])
            elif int(c[0]) < int(c[2]):
                x1, y1 = int(c[0]), int(c[2])
            else:
                continue
            res = y1 - x1
            cmd = [sys.executable, "-m", "hyb2.folding.hyb2_fold",
                   "-i", in_hyb, "-a", GENE, "-d", FASTA, "-x", str(x1 + 1)]
            if 300 > res:                                        
                cmd += ["-l", str(res + 300)]
            else:                                                
                cmd += ["-y", str(y1 + 1), "-l", "300"]
            if VARNA:
                cmd += ["-j", VARNA]
            jobs.append(cmd)

    for cmd in ui.track(jobs, "folding enriched interactions ", total=len(jobs)):
        subprocess.run(cmd, stderr=subprocess.DEVNULL if quiet else None, check=True)

from hyb2.tools.config import str2bool

def build_parser() -> argparse.ArgumentParser:
    
    p = argparse.ArgumentParser(
        prog="hyb2 compare",
        description="finds significant differences between two sets of data",
        add_help=False,
    )
    p.add_argument("--help", action="help", help="Show this help message and exit")
    p.add_argument("-V", "--verbose", action="store_true", help="show detailed output")
    p.add_argument("--config", default=None, metavar="RUN.YML", help="YAML config of args, CLI flags override it")
    p.add_argument("-i", "--input-table", dest="input_table", required=True, metavar="INPUT.HYB", help="Input table You MANUALLY GENERATED")
    p.add_argument("-o", "--output-id", dest="output_id", required=True, help="out destination")
    p.add_argument("-m", "--min-reads", dest="min_reads", type=int, default=2, help="DESeq2 chimera count filtering threshold (default=2)")
    p.add_argument("-r", "--range", dest="interaction_range", type=int, default=100, help="Range to define an interaction (default=100). 100nt from midpoint in both directions, meaning 200nt long for each defined interaction")
    p.add_argument("-q", "--limit", dest="LIMIT", type=float, default=0.95, help="Upper limit for heatmap chimeric count (default=0.95)")
    p.add_argument("-a", "--gene-id", dest="GENE", help="Gene ID of interest")
    p.add_argument("-d", "--reference", dest="FASTA", help="Fasta file used for mapping")
    p.add_argument("-j", "--varna-jar", dest="VARNA", default=None, help="Directory of VARNAcmd.jar")
    p.add_argument("-0", "--folding", dest="FOLDING", type=str2bool, default=False, metavar="BOOL", help="Folding option: false to disable, true to activate automatic folding of enriched interactions (default=false)")
    return p

from hyb2.tools.logsetup import configure_logging
from hyb2.tools.configfile import parse_with_config

def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv

    if not argv:
        print_help()
        return 0

    args = parse_with_config(build_parser(), argv)

    configure_logging(args.verbose)

    hyb2_compare(
        args.input_table, args.output_id, args.min_reads, args.interaction_range,
        args.LIMIT, args.GENE, args.FASTA, args.VARNA, args.FOLDING
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())