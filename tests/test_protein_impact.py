import random
from pathlib import Path

import pytest
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from protein_align import load_blosum62
from protein_impact import (
    CLASSES, AA_TO_CLASS, ANNOT_COLS,
    aa_class, class_change, substitution_score,
    seq_to_ambler, mutation_label,
    load_reference, known_site, annotate_row, compare_variant,
)

ROOT = Path(__file__).resolve().parents[1]
BLOSUM_FILE = ROOT / "data" / "blosum62.txt"
AA = "ACDEFGHIKLMNPQRSTVWY"
SYN = {a: {b: (5 if a == b else -1) for b in AA} for a in AA}


@pytest.fixture(scope="module")
def real():
    if not BLOSUM_FILE.exists():
        pytest.skip(f"chưa có {BLOSUM_FILE}")
    return load_blosum62(str(BLOSUM_FILE))


# ================================================================ nhóm hóa học
def test_every_aa_in_exactly_one_class():
    all_aa = "".join(CLASSES.values())
    assert sorted(all_aa) == sorted(AA)          # đủ 20 aa, không trùng
    assert set(AA_TO_CLASS) == set(AA)
    assert len(CLASSES) == 7


@pytest.mark.parametrize("aa,expected", [
    ("E", "acidic"), ("D", "acidic"), ("K", "basic"), ("R", "basic"), ("H", "basic"),
    ("Q", "amide"), ("N", "amide"), ("G", "aliphatic"), ("L", "aliphatic"),
    ("F", "aromatic"), ("W", "aromatic"), ("S", "hydroxyl"), ("T", "hydroxyl"),
    ("M", "sulfur"), ("C", "sulfur"),
])
def test_aa_class(aa, expected):
    assert aa_class(aa) == expected


@pytest.mark.parametrize("bad", ["", "AV", "B", "X", "*", "a", " ", "1", None, 5])
def test_aa_class_rejects_invalid(bad):
    with pytest.raises(ValueError):
        aa_class(bad)


@pytest.mark.parametrize("old,new,expected", [
    ("E", "K", "acidic->basic"),            # E104K
    ("Q", "K", "amide->basic"),             # Q39K
    ("G", "S", "aliphatic->hydroxyl"),      # G238S
    ("L", "F", "aliphatic->aromatic"),      # L21F
    ("T", "M", "hydroxyl->sulfur"),         # T265M
    ("R", "H", "same"),                     # cùng nhóm basic
    ("D", "E", "same"),
    ("A", "A", "same"),
])
def test_class_change(old, new, expected):
    assert class_change(old, new) == expected


def test_class_change_validates_even_when_equal():
    for bad in ("X", "*", "AV"):
        with pytest.raises(ValueError):
            class_change(bad, bad)
    with pytest.raises(ValueError):
        class_change("A", "B")


# ================================================================ điểm thay thế
def test_substitution_score_with_synthetic_matrix():
    assert substitution_score("E", "K", SYN) == -1
    assert substitution_score("E", "E", SYN) == 5


@pytest.mark.parametrize("old,new,v", [
    ("Q", "K", 1), ("E", "K", 1), ("G", "S", 0), ("L", "F", 0), ("T", "M", -1), ("R", "H", 0),
])
def test_substitution_score_real_blosum62(real, old, new, v):
    assert substitution_score(old, new, real) == v
    assert substitution_score(new, old, real) == v       # đối xứng


def test_substitution_score_rejects_invalid():
    for old, new in [("X", "K"), ("E", "*"), ("EK", "A"), ("", "A")]:
        with pytest.raises(ValueError):
            substitution_score(old, new, SYN)


# ================================================================ đánh số Ambler
@pytest.mark.parametrize("seq,amb", [
    (1, 3), (24, 26),                    # H26: aa đầu của enzyme trưởng thành
    (37, 39), (102, 104), (162, 164), (180, 182), (236, 238),
    (237, 240), (241, 244), (249, 252),  # Ambler bỏ số 239
    (250, 254), (261, 265),              # Ambler bỏ số 253
    (271, 275), (272, 276), (286, 290),
])
def test_seq_to_ambler(seq, amb):
    assert seq_to_ambler(seq) == amb


def test_seq_to_ambler_properties_over_whole_protein():
    vals = [seq_to_ambler(p) for p in range(1, 287)]
    assert vals == sorted(vals) and len(set(vals)) == 286     # tăng ngặt
    assert 239 not in vals and 253 not in vals
    assert vals[0] == 3 and vals[-1] == 290


@pytest.mark.parametrize("bad", [0, -1])
def test_seq_to_ambler_rejects_invalid(bad):
    with pytest.raises(ValueError):
        seq_to_ambler(bad)


@pytest.mark.parametrize("old,pos,new,label", [
    ("E", 102, "K", "E104K"), ("G", 236, "S", "G238S"), ("Q", 37, "K", "Q39K"),
    ("L", 19, "F", "L21F"), ("T", 261, "M", "T265M"),
])
def test_mutation_label(old, pos, new, label):
    assert mutation_label(old, pos, new) == label


# ================================================================ đối chiếu công bố
REF_CSV = """variant,aa_position_seq,aa_old,aa_new,position_as_published,numbering_system,source
TEM-3,102,E,K,104,Ambler,Salverda 2010
TEM-3,236,G,S,238,Ambler,Salverda 2010
TEM-4,102,e,k,104,Ambler,Salverda 2010
TEM-2,37,Q,K,39,Ambler,Salverda 2010
"""


@pytest.fixture
def ref_file(tmp_path):
    p = tmp_path / "reference_mutations.csv"
    p.write_text(REF_CSV, encoding="utf-8")
    return str(p)


def test_load_reference(ref_file):
    ref = load_reference(ref_file)
    assert (102, "E", "K") in ref and (236, "G", "S") in ref and (37, "Q", "K") in ref
    assert len(ref) == 3                          # (102,E,K) xuất hiện hai lần -> một phần tử
    assert all(isinstance(t[0], int) for t in ref)


def test_known_site(ref_file):
    ref = load_reference(ref_file)
    assert known_site(102, "E", "K", ref) == "E104K"
    assert known_site(236, "G", "S", ref) == "G238S"
    assert known_site(19, "L", "F", ref) == ""
    assert known_site(102, "E", "R", ref) == ""


# ================================================================ annotate_row
def _row(**kw):
    base = {"variant": "TEM-3", "aa_position": "102", "codon_old": "GAG", "codon_new": "AAG",
            "aa_old": "E", "aa_new": "K", "type": "missense", "dna_position": "304", "length": "1"}
    base.update(kw)
    return base


def test_annotate_missense_row(real, ref_file):
    ref = load_reference(ref_file)
    out = annotate_row(_row(), real, ref)
    assert out["blosum62"] == 1
    assert out["class_change"] == "acidic->basic"
    assert out["label"] == "E104K"
    assert out["known_site"] == "E104K"
    assert out["variant"] == "TEM-3" and out["codon_new"] == "AAG"   # giữ nguyên cột cũ


def test_annotate_missense_not_in_reference(real, ref_file):
    ref = load_reference(ref_file)
    out = annotate_row(_row(aa_position="19", aa_old="L", aa_new="F"), real, ref)
    assert out["label"] == "L21F" and out["known_site"] == ""
    assert out["blosum62"] == 0 and out["class_change"] == "aliphatic->aromatic"


def test_annotate_without_reference():
    out = annotate_row(_row(), SYN, reference=None)
    assert out["known_site"] == "" and out["label"] == "E104K"


@pytest.mark.parametrize("t", ["synonymous", "nonsense", "frameshift", "inframe_deletion", "start_lost"])
def test_annotate_non_missense_is_blank(t):
    out = annotate_row(_row(type=t, aa_old="", aa_new=""), SYN, reference=set())
    assert all(out[c] == "" for c in ANNOT_COLS)


def test_annotate_does_not_mutate_input():
    row = _row()
    before = dict(row)
    annotate_row(row, SYN, set())
    assert row == before and "blosum62" not in row


def test_annotate_accepts_int_position():
    out = annotate_row(_row(aa_position=102), SYN)
    assert out["label"] == "E104K"


# ================================================================ compare_variant
def test_compare_identical():
    p = "ACDEFGHIKLMNPQRSTVWY"
    r = compare_variant(p, p, SYN)
    assert r["identity"] == 1.0 and r["similarity"] == 1.0
    assert (r["matches"], r["mismatches"], r["gaps"], r["length"]) == (20, 0, 0, 20)
    assert r["aligned_ref"] == r["aligned_var"] == p
    assert r["score"] == 20 * 5


def test_compare_single_substitution():
    rng = random.Random(1)
    x = "".join(rng.choice(AA) for _ in range(30))
    y = x[:10] + ("K" if x[10] != "K" else "E") + x[11:]
    r = compare_variant(x, y, SYN)
    assert (r["matches"], r["mismatches"], r["gaps"]) == (29, 1, 0)
    assert r["identity"] == pytest.approx(29 / 30)
    assert r["score"] == 29 * 5 - 1


def test_compare_with_real_matrix_E_to_K(real):
    r = compare_variant("AEA", "AKA", real)
    assert r["score"] == 9 and r["mismatches"] == 1
    assert r["similarity"] == pytest.approx(1.0)          # E-K = +1 nên tính là tương tự
    assert r["identity"] == pytest.approx(2 / 3)


def test_compare_mismatch_count_equals_number_of_substituted_positions():
    # đây là phép kiểm tra chéo với classify_mutations: số cột lệch = số thay thế aa
    rng = random.Random(3)
    x = "".join(rng.choice(AA) for _ in range(60))
    y = list(x)
    for pos in (5, 20, 41):
        y[pos] = "K" if x[pos] != "K" else "E"
    r = compare_variant(x, "".join(y), SYN)
    assert r["mismatches"] == 3 and r["gaps"] == 0


def test_compare_rejects_invalid_input():
    with pytest.raises(ValueError):
        compare_variant("ACD*", "ACDE", SYN)
    with pytest.raises(ValueError):
        compare_variant("", "ACDE", SYN)