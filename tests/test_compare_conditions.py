"""hyb2 compare -0: the enriched interactions are folded from each condition's own .hyb
files, whatever the conditions are called (legacy needed condition_one/condition_two)."""

from hyb2.compare import hyb2_compare as hc


def test_fold_groups_follow_condition_names(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rows = [("nt1.hyb", "nt1.G.contact.txt", "NT"), ("nt2.hyb", "nt2.G.contact.txt", "NT"),
            ("ar1.hyb", "ar1.G.contact.txt", "Ar"), ("ar2.hyb", "ar2.G.contact.txt", "Ar")]
    for _, contact, _ in rows:
        (tmp_path / contact).write_text("# hybrids\nx\ty\tcount\n10\t20\t3\n")
    (tmp_path / "in.table").write_text("".join("\t".join(r) + "\n" for r in rows))

    calls = []
    monkeypatch.setattr(hc, "_differential_map", lambda *a, **k: None)
    monkeypatch.setattr(hc.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(hc, "_fold_enriched", lambda files, sign, *a: calls.append((sign, files)))

    hc.hyb2_compare("in.table", "out", 2, 100, 0.95, "G", "ref.fasta", None, True)
    assert calls == [("pos", ["nt1.hyb", "nt2.hyb"]), ("neg", ["ar1.hyb", "ar2.hyb"])]
