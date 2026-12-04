"""Saturating chimera bonus, whole-RNA scale q, and --calc-energy (chimera_energy)."""

import os
import shutil

import numpy as np
import pytest

from hyb2.folding.comrades_fold import default_alpha, normalize_arg, support_matrix, SAT_CAP

needs_rnacofold = pytest.mark.skipif(shutil.which("RNAcofold") is None or shutil.which("b2ct") is None,
                                     reason="ViennaRNA (RNAcofold, b2ct) not installed")

# a 60-nt RNA whose 1-12 pairs with 41-52, and a second RNA
SEQ_A = "GGGACUCAGUCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGACUGAGUCCCAAAAAAAA"
SEQ_B = "CCCCCCCCCCAAAAAAAAAAGGGGGGGGGG"


def _hyb_line(rid, g1, s1, e1, g2, s2, e2, dg="."):
    return "\t".join([rid, "N", dg, g1, "1", "1", str(s1), str(e1), "0", g2, "1", "1", str(s2), str(e2), "0"]) + "\n"


@pytest.fixture
def data(tmp_path):
    ref = tmp_path / "ref.fasta"
    ref.write_text(f">A\n{SEQ_A}\n>B\n{SEQ_B}\n")
    hyb = tmp_path / "x.hyb"
    hyb.write_text(
        _hyb_line("1_5", "A", 1, 12, "A", 41, 52)
        + _hyb_line("2_3", "A", 41, 52, "A", 1, 12)      # same interaction, arms in the other order
        + _hyb_line("3_1", "A", 1, 12, "B", 21, 30)      # intermolecular, not part of A's own support
        + _hyb_line("4_1", "A", 9, 5, "A", 1, 4)         # unusable (end < start)
    )
    return tmp_path, str(ref), str(hyb)


def test_saturating_bonus():
    f = os.path.join(os.path.dirname(__file__), "_tmp_bp.txt")
    with open(f, "w") as fh:
        fh.write("1\t5\t10\n2\t4\t30\n")
    try:
        m = support_matrix("cofold", 6, 1, 6, "sat:10", basepair_scores=f)
    finally:
        os.remove(f)
    assert m[0, 4] == pytest.approx(SAT_CAP * 10 / 20)       # count = q -> half the cap
    assert m[1, 3] == pytest.approx(SAT_CAP * 30 / 40)
    assert m[4, 0] == m[0, 4] and m[2, 2] == 0
    assert np.all(m < SAT_CAP)


def test_sat_needs_scale_and_arg_parsing():
    with pytest.raises(ValueError):
        support_matrix("cofold", 2, 1, 2, "sat", basepair_scores=os.devnull)
    assert normalize_arg("sat") == "sat" and normalize_arg("sat:12.5") == "sat:12.5"
    for bad in ("sat:0", "sat:x", "linear"):
        with pytest.raises(Exception):
            normalize_arg(bad)
    assert default_alpha("sat:12") == 1.0 and default_alpha("log") == 0.5


@needs_rnacofold
def test_whole_rna_q_builds_then_reuses(data, monkeypatch):
    from hyb2.folding import whole_rna_support as w
    tmp, ref, hyb = data
    q = w.whole_rna_q(hyb, ref, "A")
    path = w.support_path(hyb, "A")
    rows = [l.split() for l in open(path)]
    # both arm orders count towards the same pairs: 2 chimeras of A with itself
    assert rows and all(int(r[2]) == 2 for r in rows)
    assert all(1 <= int(r[0]) <= 12 and 41 <= int(r[1]) <= 52 for r in rows)
    assert q == pytest.approx(2.0)

    # second call reuses the saved counts without folding again
    monkeypatch.setattr(w, "fold_arms", lambda *a, **k: pytest.fail("should reuse the saved support"))
    assert w.whole_rna_q(hyb, ref, "A") == pytest.approx(q)


@needs_rnacofold
def test_whole_rna_q_two_rnas(data):
    from hyb2.folding import whole_rna_support as w
    tmp, ref, hyb = data
    q = w.whole_rna_q(hyb, ref, "A", "B")
    assert os.path.isfile(w.support_path(hyb, "A", "B"))
    assert q == pytest.approx(1.0)        # one A-B chimera


@needs_rnacofold
def test_add_energy_writes_dg_and_support(data, monkeypatch):
    from hyb2.folding import whole_rna_support as w
    from hyb2.folding.chimera_energy import add_energy
    tmp, ref, hyb = data
    out = str(tmp / "x_dg.hyb")
    add_energy(hyb, ref, out, [("A", None)])
    lines = [l.split("\t") for l in open(out)]
    assert len(lines) == 4
    assert all(float(c[2]) < 0 for c in lines[:3])      # RNAduplex energies written to column 3
    import subprocess
    a, b = SEQ_A[0:12], SEQ_A[40:52]
    direct = subprocess.run(["RNAduplex"], input=f"{a}\n{b}\n", capture_output=True, text=True).stdout
    assert float(lines[0][2]) == pytest.approx(float(direct.rsplit("(", 1)[1].rstrip(")\n")), abs=0.05)
    assert lines[3][2] == "."                           # unusable chimera left as it was
    assert open(hyb).read().count("\t.\t") == 4         # input untouched

    # the fold step reuses the support saved by the energy step
    monkeypatch.setattr(w, "fold_arms", lambda *a, **k: pytest.fail("should reuse the energy step's support"))
    assert w.whole_rna_q(out, ref, "A") == pytest.approx(2.0)


@needs_rnacofold
def test_duplex_energy_no_pairing_is_zero():
    from hyb2.folding.chimera_energy import duplex_energies
    e = duplex_energies([(">a_X_1_8\nAAAAAAAA\n", ">b_X_1_8\nCCCCCCCC\n"), (">c_X_1_6\nGCGCGC\n", ">d_X_11_16\nGCGCGC\n")], workers=2)
    assert e[0] == "0.0" and float(e[1]) < 0


@needs_rnacofold
def test_duplex_pairs_in_gene_coordinates():
    from hyb2.folding.arm_fold import run_duplex
    (e, pairs), = run_duplex([(f">r_A_1_12\n{SEQ_A[0:12]}\n", f">r_A_41_52\n{SEQ_A[40:52]}\n")])
    assert float(e) < 0 and pairs
    assert all(1 <= i <= 12 and 41 <= j <= 52 for i, j in pairs)
    assert (1, 52) in pairs or (2, 51) in pairs           # antiparallel: arm-1 start pairs arm-2 end


@needs_rnacofold
def test_arm_fold_methods_cached_separately(data):
    from hyb2.folding import whole_rna_support as w
    tmp, ref, hyb = data
    qd = w.whole_rna_q(hyb, ref, "A", arm_fold="duplex")
    qc = w.whole_rna_q(hyb, ref, "A", arm_fold="cofold")
    assert os.path.isfile(w.support_path(hyb, "A", None, "duplex"))
    assert os.path.isfile(w.support_path(hyb, "A", None, "cofold"))
    assert qd == pytest.approx(2.0) and qc == pytest.approx(2.0)
