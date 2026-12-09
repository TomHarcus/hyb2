"""Read names with tabs (Nanopore-style) and runs where no chimeras involve the RNA."""

import logging

from hyb2.common.fasta2tab import fasta_to_tab_lines
from hyb2.mapping.bowtie2_map import untab_read_names
from hyb2.mapping.make_comp_fasta import make_comp_fasta
from hyb2.mapping.solexa2fasta import solexa_to_fasta_lines

NANOPORE_FASTQ = [
    "@fd7a7e59-e7c5\tqs:f:20.4576\tst:Z:2026-07-01T04:21:52\tDS:Z:gpu:NVIDIA L40S\n",
    "TCCGGGCCTCTTGCGA\n", "+\n", "DEEFGG@AIINKKLIG\n",
    "@f0c732b3-3f9c\tqs:f:12.9996\tst:Z:2026-07-01T04:21:53\n",
    "CTTCTTGTTCATAGTTATCGC\n", "+\n", ")('&&(&&&&')&''''0123\n",
    "@a1b2c3d4-0000\tqs:f:15.0\n",
    "TCCGGGCCTCTTGCGA\n", "+\n", "DEEFGG@AIINKKLIG\n",
]


def _collapsed(fasta_lines):
    out = list(make_comp_fasta(fasta_to_tab_lines(fasta_lines)))
    return {out[i + 1].strip(): out[i].strip() for i in range(0, len(out), 2)}


def test_fastq_names_with_tabs_keep_sequences():
    fasta = list(solexa_to_fasta_lines(NANOPORE_FASTQ))
    assert fasta[0] == ">@fd7a7e59-e7c5 qs:f:20.4576 st:Z:2026-07-01T04:21:52 DS:Z:gpu:NVIDIA L40S"
    assert "\t" not in "".join(fasta)
    seqs = _collapsed(fasta)
    # the two identical reads collapse into one record with count 2; no tag is taken as a sequence
    assert set(seqs) == {"TCCGGGCCTCTTGCGA", "CTTCTTGTTCATAGTTATCGC"}
    assert seqs["TCCGGGCCTCTTGCGA"] == ">1_2"


def test_fasta_names_with_tabs_keep_sequences():
    fasta = [">r1\tqs:f:20.4\n", "TCCGGGCCTCTTGCGA\n", ">r2\tqs:f:13.0\n", "CTTCTTGTTCATAGTTATCGC\n"]
    untabbed = list(untab_read_names(fasta))
    assert untabbed[0] == ">r1 qs:f:20.4\n" and untabbed[1] == "TCCGGGCCTCTTGCGA\n"
    assert set(_collapsed(untabbed)) == {"TCCGGGCCTCTTGCGA", "CTTCTTGTTCATAGTTATCGC"}


def test_illumina_names_unchanged():
    fastq = ["@M001:1:FC:1:1101:1000:2000 1:N:0:ACGT\n", "ACGTACGTACGTACGTAA\n", "+\n", "IIIIIIIIIIIIIIIIII\n"]
    assert list(solexa_to_fasta_lines(fastq))[0] == ">@M001:1:FC:1:1101:1000:2000 1:N:0:ACGT"


def _hyb_line(g1, g2):
    return "\t".join(["1_1", "ACGT", ".", g1, "1", "1", "1", "20", "0", g2, "1", "1", "30", "50", "0"]) + "\n"


def test_chimeras_with_gene(tmp_path):
    from hyb2.hyb2 import chimeras_with_gene
    hyb = tmp_path / "x.hyb"
    hyb.write_text(_hyb_line("A", "A") + _hyb_line("A", "B") + _hyb_line("B", "B"))
    assert chimeras_with_gene(str(hyb), "A") == 2
    assert chimeras_with_gene(str(hyb), "C") == 0
    hyb.write_text("")
    assert chimeras_with_gene(str(hyb), "A") == 0


def test_viewpoint_skips_when_no_chimeras(tmp_path, monkeypatch, caplog):
    from hyb2.viewpoint.plot_viewpoint import plot_viewpoint
    monkeypatch.chdir(tmp_path)
    (tmp_path / "ref.fasta").write_text(">A\nACGTACGTACGT\n>B\nGGGGCCCC\n")
    empty = tmp_path / "empty.hyb"
    empty.write_text("")
    other = tmp_path / "other.hyb"
    other.write_text(_hyb_line("B", "B"))
    with caplog.at_level(logging.WARNING):
        assert plot_viewpoint(str(empty), "ref.fasta", gene_1="A", gene_2=None) is None
        assert plot_viewpoint(str(other), "ref.fasta", gene_1="A", gene_2=None) is None
    assert "viewpoint graph skipped" in caplog.text
