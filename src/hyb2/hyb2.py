""" Port of hyb2

The main orchestrator that ties in the whole pipeline

"""

def print_help():
    print("Usage:")
    print("hyb2 -i <input.fastq/sam> -d <fasta_file> -o <output_ID> -a <gene_ID_1> -x <start_coord_1> -y <start_coord_2> -l <length_of_fragments>")
    print("Options:")
    print("\t --verbose (-V) add if you want verbose mode on")
    print("\t --config input args in one yaml file")
    print("\t--input (-i) input fastq/sam file/hyb")
    print("\t--reference (-d) fasta file used for mapping")
    print("\t--output-id (-o) output ID")
    print("\t--blast-threshold (-v) BLAST threshold (default=0.1)")
    print("\t--max-overlap (-m) maximum overlap (default=4)")
    print("\t--max-hits (-h) maximum hits per sequence (default=10)")
    print("\t--gene-1 (-a) gene ID of interest")
    print("\t--gene-2 (-b) second gene ID of interest (if different)")
    print("\t--heatmap-quantile (-q) upper limit for heatmap chimeric count (default=0.95)")
    print("\t--x-start (-x) start coordinate of 1st strand/gene for zoomed-in contact and folding")
    print("\t--y-start (-y) start coordinate of 2nd strand/gene for zoomed-in contact and folding")
    print("\t--length (-l) length of fragments for zoomed-in contact and folding")
    print("\t--varna-jar (-j) directory of VARNAcmd.jar (default set when installing hyb2)")
    print("\t--arm-fold how each chimera's two arms are paired to count supported base pairs: 'duplex' (RNAduplex) or 'cofold' (RNAcofold) (default='duplex')")
    print("\t--calc-energy (-e) writes each chimera's interaction energy (RNAduplex dG) to column 3 (a .hyb input is copied to <name>_dg.hyb) and saves the whole-RNA chimera support used to scale CPLfold's bonus (default=false)")
    print("\t--fold-backend (-r) folding algorithm: 'cplfold' for CPLfold (default), 'vienna' or '1' for ViennaRNA RNAfold, 'mfold' for mfold 3.6")
    print("\t--interactive (-0) interactive mode for VARNA pop-up: false to disable, true to activate (default=false)")
    print("\t--reproducible deterministic run-to-run output (adds bowtie2 --reorder)")
    print("\t--adapter 3' adapter trimmed with cutadapt before mapping; 'none' to skip (default=TGGAATTCTCGGGTGCCAAGG)")
    print("\t--min-length minimum read length after trimming (default=18)")
    print("\t--seed-length bowtie2 seed length -L (default=10; legacy 16)")
    print("\t--score-min bowtie2 --score-min (default=L,15,0; legacy L,18,0)")
    print("\t--bowtie2-args extra bowtie2 arguments, quoted, appended to the command")
    print("\t--support-matrix reuse a pre-built support matrix instead of rebuilding it (the .basepair_scores.txt file)")

    # folding parameters
    print("")
    print("Optional configs for cplfold")
    print("\t--alpha cplfold bonus weight (default: 1 for sat, 0.5 for log, 0.03 for raw)")
    print("\t--beta cplfold bonus weight (default=0.0)")
    print("\t--normalize cplfold chimera bonus: 'sat' = 3.6*count/(count+q) kcal/mol, q from the whole RNA; 'sat:Q' sets q; 'log' = log(count+1); 'raw' = count (default='sat')")
    print("\t--beam-size cplfold beam size (default=200)")
    print("\t--energy-delta cplfold energy delta (default=5.0)")
    print("\t--max-phase1 cplfold max phase 1 (default=10)")
    print("\t--max-phase2 cplfold max phase 2 (default=5)")
    print("\t--allow-pseudoknot toggle for cplfold pseudoknot generation; slow on long RNAs (default=false)")
    print("\t--support cplfold support matrix: cofold (default), coverage, gaussian")
    print("\t--energy-model cplfold energy model: 'DP09', 'DP03', 'CC06', 'CC09', 'RE' (default='DP09')")

    print("")

    print("To only plot contact density map after generating hyb output:")
    print("hyb2 -i <output.hyb> -a <gene_ID_1>")
    print("Or:")
    print("hyb2 coverage -i <output.hyb> -a <gene_ID_1> -w <x_coord_1> -x <x_coord_2> -y <y_coord_1> -z <y_coord_2>")
    print("\t --verbose (-V) add if you want verbose mode on")
    print("\t --config input args in one yaml file")
    print("\t--input (-i) output.hyb from running hyb2")
    print("\t--gene-1 (-a) gene ID of interest")
    print("\t--gene-2 (-b) second gene ID of interest (if different)")
    print("\t--limit (-q) upper limit for heatmap chimeric count (default=0.95)")
    print("\t--x1 (-w) start coordinate of x1 for zoomed-in contact")
    print("\t--x2 (-x) start coordinate of x2 for zoomed-in contact")
    print("\t--y1 (-y) start coordinate of y1 for zoomed-in contact (or 2nd gene coord_1 if -b)")
    print("\t--y2 (-z) start coordinate of y2 for zoomed-in contact (or 2nd gene coord_2 if -b)")

    print("")

    print("To only fold RNA structures:")
    print("hyb2 fold -i <output.hyb> -d <fasta_file> -a <gene_ID_1> -x <start_coord_1> -y <start_coord_2> -l <length_of_fragments>")
    print("\t --verbose (-V) add if you want verbose mode on")
    print("\t --config input args in one yaml file")
    print("\t--input (-i) output.hyb from running hyb2")
    print("\t--reference (-d) fasta file used for mapping")
    print("\t--gene-1 (-a) gene ID of interest")
    print("\t--gene-2 (-b) second gene ID of interest (if different)")
    print("\t--x-start (-x) start coordinate of 1st strand/gene for folding")
    print("\t--y-start (-y) start coordinate of 2nd strand/gene for folding")
    print("\t--length (-l) length of fragment")
    print("\t--varna-jar (-j) directory of VARNAcmd.jar (default set when installing hyb2)")
    print("\t--fold-backend (-r) folding algorithm: 'cplfold' for CPLfold (default), 'vienna' or '1' for ViennaRNA RNAfold, 'mfold' for mfold 3.6")
    print("\t--interactive (-0) interactive mode for VARNA pop-up: false to disable, true to activate (default=false)")
    print("\t--support-matrix reuse a pre-built support matrix instead of rebuilding it (the .basepair_scores.txt file)")

    # folding parameters
    print("")
    print("Optional configs for cplfold")
    print("\t--alpha cplfold bonus weight (default: 1 for sat, 0.5 for log, 0.03 for raw)")
    print("\t--beta cplfold bonus weight (default=0.0)")
    print("\t--normalize cplfold chimera bonus: 'sat' = 3.6*count/(count+q) kcal/mol, q from the whole RNA; 'sat:Q' sets q; 'log' = log(count+1); 'raw' = count (default='sat')")
    print("\t--beam-size cplfold beam size (default=200)")
    print("\t--energy-delta cplfold energy delta (default=5.0)")
    print("\t--max-phase1 cplfold max phase 1 (default=10)")
    print("\t--max-phase2 cplfold max phase 2 (default=5)")
    print("\t--allow-pseudoknot toggle for cplfold pseudoknot generation; slow on long RNAs (default=false)")
    print("\t--support cplfold support matrix: cofold (default), coverage, gaussian")
    print("\t--energy-model cplfold energy model: 'DP09', 'DP03', 'CC06', 'CC09', 'RE' (default='DP09')")

    print("")

    print("To compare between datasets after generating hyb2 files:")
    print("hyb2 compare -i <input.table> -o <output_id> -a <gene_id> -d <fasta_file>")
    print("Run hyb2 compare without options for more help details regarding hyb2 compare")

    print("")

    print("Any other queries, email me at laujianyou@live.com")

    return 0

from pathlib import Path

import sys
import re

from hyb2.mapping.fasta_hyb2_formatting import fasta_hyb2_formatting
from hyb2.mapping.bowtie2_map import bowtie2_map, MAPPING_DEFAULTS
from hyb2.chimera import sam_composition
from hyb2.coverage.hyb2_coverage import hyb2_coverage
from hyb2.viewpoint.plot_viewpoint import plot_viewpoint
from hyb2.folding import hyb2_fold
from hyb2.tools.config import CPL_DEFAULTS
from hyb2.tools.tmp import ensure_offtmp_tmpdir


import logging

log = logging.getLogger(__name__)

from hyb2.tools import ui
steps = ui.Steps()

def _check_gene(gene, db, current_text, reformatted):
    # Fail early and clearly if the -a/-b gene name is not in the reference.

    if gene is None:
        return

    headers = [l for l in current_text.splitlines() if l.startswith(">")]
    if any(re.search(gene, h) for h in headers):
        return

    names = ", ".join(h[1:].split()[0] for h in headers) or "(none)"
    hint = (
        "\nThe reference contained '|', so its headers were reformatted "
        "('|'->'_', '_'->'-') before use -- an underscore in your header "
        "became a dash. Use pipe-delimited headers (e.g. '>Zika|virusRNA', "
        "which becomes 'Zika_virusRNA') so the reference matches your reads/SAM."
        if reformatted else ""
    )
    raise ValueError(
        f"gene '{gene}' not found in reference '{db}'.\n"
        f"Available genes: {names}.{hint}"
    )


def chimeras_with_gene(hyb_path, gene):
    """Number of chimeras in a .hyb file with at least one arm on `gene`."""
    n = 0
    with open(hyb_path) as f:
        for line in f:
            c = line.split("\t", 10)
            if len(c) > 9 and gene in (c[3], c[9]):
                n += 1
    return n


def run(in_file, db, out, *, hmax, blast_threshold, max_overlap,
        gene_1, gene_2, limit, x_coord, y_coord, length, varna, fold,
        interactive=False, reproducible=False, support_matrix=None, alpha=CPL_DEFAULTS["alpha"], beta=CPL_DEFAULTS["beta"],
        normalize=CPL_DEFAULTS["normalize"], beam_size=CPL_DEFAULTS["beam_size"],
        energy_delta=CPL_DEFAULTS["energy_delta"], max_phase1=CPL_DEFAULTS["max_phase1"],
        max_phase2=CPL_DEFAULTS["max_phase2"], allow_pseudoknot=CPL_DEFAULTS["allow_pseudoknot"],
        energy_model=CPL_DEFAULTS["energy_model"], support=CPL_DEFAULTS["support"],
        adapter=MAPPING_DEFAULTS["adapter"], min_length=MAPPING_DEFAULTS["min_length"],
        seed_length=MAPPING_DEFAULTS["seed_length"], score_min=MAPPING_DEFAULTS["score_min"],
        bowtie2_args=None, calc_energy=False, arm_fold="duplex"):

    ensure_offtmp_tmpdir()
    
    steps.start("Processing input")

    if gene_2 and not gene_1:
        raise ValueError("-b/--gene-2 requires -a/--gene-1")
    if length and x_coord is None:
        raise ValueError("-l/--length requires -x/--x-start")
    if (x_coord or y_coord or length) and not gene_1:
        raise ValueError("coordinate/fold options (-x/-y/-l) require a gene (-a)")

    """
    Step 1: 
    process SAM files to Hyb format
    """

    db_text = Path(db).read_text()
    reformatted = "|" in db_text

    if reformatted:
        formatted = fasta_hyb2_formatting(db_text)
        db = db.replace(".fasta", ".hyb.fasta", 1)
        Path(db).write_text(formatted)
        db_text = formatted

    # Check the gene names against the (possibly reformatted) reference now, so a
    # name mismatch fails with a clear message here rather than as a cryptic
    # error deep in the viewpoint/fold code later.
    _check_gene(gene_1, db, db_text, reformatted)
    _check_gene(gene_2, db, db_text, reformatted)

    # split to determine what file type
    ext = in_file.split(".")
    mappable = ext[-1] in ("fasta", "fastq") or ext[-2:] == ["fastq", "gz"] or ext[-2:] == ["fasta", "gz"]
    hyb_path = f"{out}.hyb"

    if ext[-1] == "hyb":
        out = in_file.replace(".hyb", "", 1)
        hyb_path = in_file
        log.info("Hyb format as input detected")

    else:
        if Path(hyb_path).is_file():
            raise FileExistsError(
                f"{hyb_path} already exists: delete it, move it, or change output_id to avoid overwriting"
            )
        if mappable:
            bowtie2_map(in_file, db, out, reproducible=reproducible, adapter=adapter,
                        min_length=min_length, seed_length=seed_length, score_min=score_min,
                        bowtie2_args=bowtie2_args)
            log.info("SAM file generated")
            sam = f"{out}.sam"

        else:
            log.info("Sam format as input detected")
            sam = in_file

        sam_composition.run(sam, out=out, hmax=hmax, blast_threshold=blast_threshold, max_overlap=max_overlap)
        log.info("Hyb file generated")


    if calc_energy:
        # fold every chimera once: dG into column 3, plus the whole-RNA chimera support
        # that scales CPLfold's bonus for the gene(s) about to be folded
        from hyb2.folding.chimera_energy import add_energy
        steps.start("Chimera folding energy (this can take a while)")
        energy_hyb = hyb_path if ext[-1] != "hyb" else hyb_path[:-4] + "_dg.hyb"
        genes = []
        if gene_1:
            genes.append((gene_1, None))
            if gene_2 and gene_2 != gene_1:
                genes.append((gene_1, gene_2))
        add_energy(hyb_path, db, energy_hyb, genes, arm_fold=arm_fold)
        if energy_hyb != hyb_path:
            log.info(f"chimeras with folding energy written to {energy_hyb}")
        hyb_path = energy_hyb

    """
    Step 2:
    Plot contact density map of selected genes
    """

    if not gene_1:
        log.info("generated hyb file only")
        return

    n_gene = chimeras_with_gene(hyb_path, gene_1)
    if n_gene == 0:
        log.warning(f"no chimeras with {gene_1} were found in {hyb_path}: contact maps, viewpoint "
                    "graph and folding are skipped. Check that reads map to it (e.g. the adapter "
                    "and the reference) and that -a matches its name in the reference.")
        return

    if gene_1:
        steps.start("Contact density maps")
        hyb2_coverage(hyb_path, gene_1, gene_2=None, limit=limit, x1=None, x2=None, y1=None, y2=None)

    if gene_2:
        hyb2_coverage(hyb_path, gene_1, gene_2, limit=limit, x1=None, x2=None, y1=None, y2=None)
    else:
        log.debug("To plot contact density map of second gene, add to command -b <gene_ID_2>")


    if not gene_2 and not y_coord and length:

        x_end = x_coord + length - 1
        hyb2_coverage(hyb_path, gene_1, gene_2=None, limit=limit, x1=x_coord, x2=x_end, y1=x_coord, y2=x_end)

    elif not gene_2 and y_coord and length:

        x_end = x_coord + length - 1
        y_end = y_coord + length - 1
        hyb2_coverage(hyb_path, gene_1, gene_2=None, limit=limit, x1=x_coord, x2=x_end, y1=y_coord, y2=y_end)

    elif gene_2 and y_coord and length:

        x_end = x_coord + length - 1
        y_end = y_coord + length - 1
        hyb2_coverage(hyb_path, gene_1, gene_2, limit=limit, x1=x_coord, x2=x_end, y1=y_coord, y2=y_end)

    else:
        log.info("To plot zoomed-in contact density map, add to command: -x <x_coord> -y <y_coord> -l <length>")

    # Plot viewpoint graphs of selected genes

    if not gene_2:
        steps.start("Viewpoint graph")
        plot_viewpoint(hyb_path, db, gene_1=gene_1, gene_2=None)

    else:
        steps.start("Viewpoint graph")
        plot_viewpoint(hyb_path, db, gene_1=gene_1, gene_2=gene_2)

    """
    Step 3:
    generate RNA secondary structure of selected strands
    """

    if x_coord and length and not gene_2 and not y_coord:
        steps.start(f"Folding {gene_1} (this can take a while)")
        hyb2_fold.run(hyb_path, GENE_1=gene_1, GENE_2=None, FASTA_1=db,
              x_coord=x_coord, y_coord=None, length=length,
              VARNA=varna, interactive=interactive, FOLD=fold, support_matrix=support_matrix,
              alpha=alpha, beta=beta, normalize=normalize, beam_size=beam_size,
              energy_delta=energy_delta, max_phase1=max_phase1,
              max_phase2=max_phase2, allow_pseudoknot=allow_pseudoknot, energy_model=energy_model, support=support, arm_fold=arm_fold)

    elif x_coord and length and not gene_2 and y_coord:
        steps.start(f"Folding {gene_1} (this can take a while)")
        hyb2_fold.run(hyb_path, GENE_1=gene_1, GENE_2=None, FASTA_1=db,
              x_coord=x_coord, y_coord=y_coord, length=length,
              VARNA=varna, interactive=interactive, FOLD=fold, support_matrix=support_matrix,
              alpha=alpha, beta=beta, normalize=normalize, beam_size=beam_size,
              energy_delta=energy_delta, max_phase1=max_phase1,
              max_phase2=max_phase2, allow_pseudoknot=allow_pseudoknot, energy_model=energy_model, support=support, arm_fold=arm_fold)

    elif x_coord and length and gene_2 and y_coord:
        steps.start(f"Folding {gene_1} with {gene_2} (this can take a while)")
        hyb2_fold.run(hyb_path, GENE_1=gene_1, GENE_2=gene_2, FASTA_1=db,
              x_coord=x_coord, y_coord=y_coord, length=length,
              VARNA=varna, interactive=interactive, FOLD=fold, support_matrix=support_matrix,
              alpha=alpha, beta=beta, normalize=normalize, beam_size=beam_size,
              energy_delta=energy_delta, max_phase1=max_phase1,
              max_phase2=max_phase2, allow_pseudoknot=allow_pseudoknot, energy_model=energy_model, support=support, arm_fold=arm_fold)

    else:
        log.info("No options specified to generate secondary structure")

    log.info("Analysis completed")
    log.info("To compare between different datasets and plot differential coverage map, similarity heatmap, and differential structures, use:")
    log.info("hyb2 compare -i <input.table> -a <gene_ID> -d <fasta>")
    log.info("For more details, run: hyb2 compare")