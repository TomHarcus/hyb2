"""hyb2 compare -0: the enriched interactions are folded from each condition's own .hyb
files, whatever the conditions are called (legacy needed condition_one/condition_two)."""

from hyb2.compare import hyb2_compare as hc


def test_fold_groups_follow_condition_names(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rows = [("nt1.hyb", "nt1.G.contact.txt", "NT"), ("nt2.hyb", "nt2.G.contact.txt", "NT"),
            ("ar1.hyb", "ar1.G.contact.txt", "Ar"), ("ar2.hyb", "ar2.G.contact.txt", "Ar")]
    chimera = "\t".join(["1_1", "N", ".", "G", "1", "1", "1", "20", "0", "G", "1", "1", "30", "50", "0"]) + "\n"
    for hyb, contact, _ in rows:
        (tmp_path / contact).write_text("# hybrids\nx\ty\tcount\n10\t20\t3\n")
        (tmp_path / hyb).write_text(chimera)
    (tmp_path / "in.table").write_text("".join("\t".join(r) + "\n" for r in rows))

    calls = []
    monkeypatch.setattr(hc, "_differential_map", lambda *a, **k: None)
    monkeypatch.setattr(hc.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(hc, "_fold_enriched", lambda files, sign, *a: calls.append((sign, files)))

    hc.hyb2_compare("in.table", "out", 2, 100, 0.95, "G", "ref.fasta", None, True)
    assert calls == [("pos", ["nt1.hyb", "nt2.hyb"]), ("neg", ["ar1.hyb", "ar2.hyb"])]


def test_library_sizes_from_sam_or_hyb(tmp_path):
    from hyb2.compare.library_size import library_sizes
    sam = ("@HD\tVN:1.0\n"
           "1_5\t0\tG\t1\t255\t20M\t*\t0\t0\tA\tI\n"
           "1_5\t256\tG\t40\t255\t20M\t*\t0\t0\tA\tI\n"      # same read again: counted once
           "2_9\t0\tOther\t1\t255\t20M\t*\t0\t0\tA\tI\n"     # other RNA
           "3_1\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"             # unmapped
           "4_2\t16\tG\t9\t255\t20M\t*\t0\t0\tA\tI\n")       # read count in ID ignored
    line = lambda g1, g2: "\t".join(["1_1", "N", ".", g1, "1", "1", "1", "20", "0", g2, "1", "1", "30", "50", "0"]) + "\n"
    for n in ("a", "b"):
        (tmp_path / f"{n}.sam").write_text(sam)
        (tmp_path / f"{n}.hyb").write_text(line("G", "G") + line("G", "Other") + line("Other", "Other"))
    hybs = [str(tmp_path / "a.hyb"), str(tmp_path / "b.hyb")]
    assert library_sizes(hybs, "G")[0] == [2, 2]
    (tmp_path / "b.sam").unlink()                      # one SAM missing -> all use chimeras
    sizes, source = library_sizes(hybs, "G")
    assert sizes == [2, 2] and "chimeras" in source


def test_input_table_fourth_column(tmp_path):
    t = tmp_path / "t.table"
    t.write_text("a.hyb\ta.G.contact.txt\tNT\t7521331\nb.hyb\tb.G.contact.txt\tAr\t3152902\n")
    rows, sizes = hc._read_input_table(str(t))
    assert rows == [("a.hyb", "a.G.contact.txt", "NT"), ("b.hyb", "b.G.contact.txt", "Ar")]
    assert sizes == [7521331, 3152902]
    t.write_text("a.hyb\ta.G.contact.txt\tNT\nb.hyb\tb.G.contact.txt\tAr\n")
    assert hc._read_input_table(str(t))[1] is None
    t.write_text("a.hyb\ta.G.contact.txt\tNT\t100\nb.hyb\tb.G.contact.txt\tAr\n")
    import pytest
    with pytest.raises(ValueError):
        hc._read_input_table(str(t))
