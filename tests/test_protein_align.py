import random
from pathlib import Path

import pytest
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from protein_align import (
    load_blosum62, check_protein, build_score_matrix, traceback_global,
    alignment_score, global_align, remove_gaps, protein_stats,
)
import global_alignment as dna  # align.py (DNA), dùng để đối chiếu

ROOT = Path(__file__).resolve().parents[1]
BLOSUM_FILE = ROOT / "data" / "blosum62.txt"
AA = "ACDEFGHIKLMNPQRSTVWY"


def _sym(pairs):
    d = {}
    for (a, b), v in pairs.items():
        d.setdefault(a, {})[b] = v
        d.setdefault(b, {})[a] = v
    return d


# giá trị lấy từ BLOSUM62
TINY = _sym({
    ("A", "A"): 4, ("C", "C"): 9, ("G", "G"): 6, ("E", "E"): 5, ("K", "K"): 5,
    ("A", "C"): 0, ("A", "G"): 0, ("A", "E"): -1, ("A", "K"): -1,
    ("C", "G"): -3, ("C", "E"): -4, ("C", "K"): -3,
    ("G", "E"): -2, ("G", "K"): -2, ("E", "K"): 1,
})
SYN = {a: {b: (5 if a == b else -1) for b in AA} for a in AA}


@pytest.fixture(scope="module")
def real():
    if not BLOSUM_FILE.exists():
        pytest.skip(f"chưa có {BLOSUM_FILE}")
    return load_blosum62(str(BLOSUM_FILE))


def rand_protein(rng, n):
    return "".join(rng.choice(AA) for _ in range(n))


# ================================================================ load_blosum62
MINI_FILE = """# comment 1
# comment 2

   A  C  G
A  4  0  0
C  0  9 -3

G  0 -3  6
"""


def _write(tmp_path, text):
    p = tmp_path / "m.txt"
    p.write_text(text, encoding="utf-8")
    return str(p)


def test_load_skips_comments_and_blank_lines(tmp_path):
    D = load_blosum62(_write(tmp_path, MINI_FILE))
    assert set(D) == {"A", "C", "G"}
    assert D["C"]["G"] == -3 and D["G"]["C"] == -3
    assert D["C"]["C"] == 9
    assert all(isinstance(v, int) for row in D.values() for v in row.values())


def test_load_rejects_asymmetric_matrix(tmp_path):
    bad = MINI_FILE.replace("C  0  9 -3", "C  1  9 -3")   # D[C][A]=1 nhưng D[A][C]=0
    with pytest.raises(ValueError):
        load_blosum62(_write(tmp_path, bad))


def test_load_rejects_wrong_row_length(tmp_path):
    bad = MINI_FILE.replace("A  4  0  0", "A  4  0")
    with pytest.raises(ValueError):
        load_blosum62(_write(tmp_path, bad))


def test_load_rejects_missing_row(tmp_path):
    bad = "   A  C  G\nA  4  0  0\nC  0  9 -3\n"           # thiếu hàng G
    with pytest.raises(ValueError):
        load_blosum62(_write(tmp_path, bad))


def test_load_rejects_non_integer(tmp_path):
    bad = MINI_FILE.replace("C  0  9 -3", "C  0  9 x")
    with pytest.raises(ValueError):
        load_blosum62(_write(tmp_path, bad))


def test_real_blosum62_shape_and_symmetry(real):
    assert len(real) == 24
    assert all(set(row) == set(real) for row in real.values())
    for a in real:
        for b in real:
            assert real[a][b] == real[b][a]
    assert all(real[a][a] > 0 for a in AA)         # đường chéo của 20 aa đều dương


@pytest.mark.parametrize("a,b,v", [
    ("A", "A", 4), ("W", "W", 11), ("C", "C", 9),
    ("E", "K", 1), ("Q", "K", 1), ("G", "S", 0), ("R", "H", 0),
    ("L", "F", 0), ("M", "T", -1), ("T", "M", -1),
])
def test_real_blosum62_known_values(real, a, b, v):
    assert real[a][b] == v


def test_tiny_matrix_agrees_with_real_blosum62(real):
    for a in TINY:
        for b in TINY:
            assert TINY[a][b] == real[a][b]


# ================================================================ check_protein
def test_check_protein_accepts_all_20():
    check_protein(AA)


@pytest.mark.parametrize("bad", ["", "ACDB", "ACD*", "acd", "AC D", "AC1", "ACX"])
def test_check_protein_rejects(bad):
    with pytest.raises(ValueError):
        check_protein(bad)


# ================================================================ build_score_matrix
def test_build_hand_example_AC_vs_AG():
    # gap -4. A-A=4, C-G=-3, A-G=0, C-A=0
    assert build_score_matrix("AC", "AG", TINY, gap=-4) == [
        [0, -4, -8],
        [-4, 4, 0],
        [-8, 0, 1],
    ]


def test_build_shape_and_first_row_col():
    m = build_score_matrix("ACGEK", "AG", TINY, gap=-4)
    assert len(m) == 6 and all(len(r) == 3 for r in m)
    assert [m[i][0] for i in range(6)] == [0, -4, -8, -12, -16, -20]
    assert m[0] == [0, -4, -8]


def test_build_uses_given_gap():
    m = build_score_matrix("AC", "AG", TINY, gap=-7)
    assert m[0] == [0, -7, -14] and [m[0][0], m[1][0], m[2][0]] == [0, -7, -14]


# ================================================================ traceback + global_align
def test_traceback_hand_example():
    m = build_score_matrix("AC", "AG", TINY, gap=-4)
    assert traceback_global("AC", "AG", m, TINY, gap=-4) == ("AC", "AG")


def test_global_align_hand_example():
    assert global_align("AC", "AG", TINY) == (1, "AC", "AG")


def test_identical_sequences_score_is_sum_of_diagonal():
    s = "ACGEK"
    score, ax, ay = global_align(s, s, TINY)
    assert score == 4 + 9 + 6 + 5 + 5
    assert ax == ay == s


def test_single_substitution_no_gap():
    # A-A 4, G-C -3, A-A 4
    assert global_align("AGA", "ACA", TINY) == (5, "AGA", "ACA")


def test_tie_break_diag_then_up_then_left():
    # giống test AAAA/AA của align.py: các gap dồn về bên trái
    assert global_align("AAAA", "AA", SYN, gap=-4) == (2, "AAAA", "--AA")
    assert global_align("AA", "AAAA", SYN, gap=-4) == (2, "--AA", "AAAA")


@pytest.mark.parametrize("seed", range(5))
def test_one_deleted_residue_gives_exactly_one_gap(seed):
    rng = random.Random(seed)
    x = rand_protein(rng, 30)
    k = rng.randrange(30)
    y = x[:k] + x[k + 1:]
    score, ax, ay = global_align(x, y, SYN, gap=-4)
    assert score == 29 * 5 - 4
    assert ay.count("-") == 1 and ax.count("-") == 0
    assert remove_gaps(ay) == y


def test_real_matrix_substitution_E_to_K(real):
    # A-A 4 + E-K 1 + A-A 4 = 9, không có gap
    assert global_align("AEA", "AKA", real) == (9, "AEA", "AKA")


def test_global_align_rejects_invalid_input():
    for bad in ("", "AC*", "acg", "ACB"):
        with pytest.raises(ValueError):
            global_align(bad, "ACG", SYN)
        with pytest.raises(ValueError):
            global_align("ACG", bad, SYN)


# ================================================================ alignment_score
def test_alignment_score_hand():
    assert alignment_score("AC", "AG", TINY) == 1          # 4 + (-3)
    assert alignment_score("A-C", "AGC", TINY) == 4 - 4 + 9


def test_alignment_score_errors():
    with pytest.raises(ValueError):
        alignment_score("AC", "A", TINY)
    with pytest.raises(ValueError):
        alignment_score("A-C", "A-C", TINY)


# ================================================================ remove_gaps
def test_remove_gaps():
    assert remove_gaps("A--C-G") == "ACG"
    assert remove_gaps("ACG") == "ACG"
    assert remove_gaps("---") == ""


# ================================================================ bất biến trên cặp ngẫu nhiên
@pytest.mark.parametrize("seed", range(12))
def test_invariants_on_random_pairs(seed):
    rng = random.Random(seed)
    x = rand_protein(rng, rng.randint(5, 40))
    y = rand_protein(rng, rng.randint(5, 40))
    score, ax, ay = global_align(x, y, SYN)
    assert len(ax) == len(ay)
    assert remove_gaps(ax) == x and remove_gaps(ay) == y
    assert not any(a == "-" and b == "-" for a, b in zip(ax, ay))
    # điểm tính lại từ chuỗi đã gióng phải bằng điểm của bảng DP
    assert alignment_score(ax, ay, SYN) == score
    assert build_score_matrix(x, y, SYN)[-1][-1] == score
    # đối xứng
    assert global_align(y, x, SYN)[0] == score


@pytest.mark.parametrize("seed", range(5))
def test_invariants_with_real_matrix(real, seed):
    rng = random.Random(100 + seed)
    x = rand_protein(rng, rng.randint(10, 40))
    y = rand_protein(rng, rng.randint(10, 40))
    score, ax, ay = global_align(x, y, real)
    assert remove_gaps(ax) == x and remove_gaps(ay) == y
    assert build_score_matrix(x, y, real)[-1][-1] == score
    assert global_align(y, x, real)[0] == score


# ================================================================ đối chiếu với align.py (DNA)
@pytest.mark.parametrize("seed", range(15))
def test_matches_dna_align_when_scoring_is_equivalent(seed):
    # chuỗi chỉ gồm A, C, G, T (đều là ký tự aa hợp lệ); ma trận SYN tương đương
    # match=5, mismatch=-1. Hai cài đặt phải ra đúng cùng (score, ax, ay), kể cả tie-break.
    rng = random.Random(seed)
    x = "".join(rng.choice("ACGT") for _ in range(rng.randint(5, 40)))
    y = "".join(rng.choice("ACGT") for _ in range(rng.randint(5, 40)))
    assert global_align(x, y, SYN, gap=-4) == dna.global_align(x, y, match=5, mismatch=-1, gap=-4)


# ================================================================ hòa điểm giữa gap bên trên và gap bên trái
@pytest.mark.parametrize("x,y,expected", [
    ("TGTG", "GCGT", ("-TGTG", "GCGT-")),
    ("CTAGC", "GCT", ("-CTAGC", "GCT---")),
    ("CTTTCTGC", "AGGGGCT", ("-CTTTCTGC", "AGGGGCT--")),
])
def test_tie_break_up_before_left(x, y, expected):
    # các cặp này có nhiều đường đi cùng điểm tối ưu; khi không đi chéo được thì
    # truy vết phải ưu tiên gap ở y (đi lên) trước gap ở x (đi sang trái)
    score, ax, ay = global_align(x, y, SYN, gap=-4)
    assert (ax, ay) == expected
    assert dna.global_align(x, y, match=5, mismatch=-1, gap=-4) == (score, ax, ay)


@pytest.mark.parametrize("seed", range(60))
def test_matches_dna_align_on_short_pairs_with_many_ties(seed):
    # chuỗi ngắn, bảng chữ 4 ký tự: rất hay có nhiều đường đi cùng điểm
    rng = random.Random(1000 + seed)
    x = "".join(rng.choice("ACGT") for _ in range(rng.randint(2, 8)))
    y = "".join(rng.choice("ACGT") for _ in range(rng.randint(2, 8)))
    assert global_align(x, y, SYN, gap=-4) == dna.global_align(x, y, match=5, mismatch=-1, gap=-4)


# ================================================================ protein_stats
def test_stats_hand_with_gap_and_mismatch():
    # A/A khớp, C/G lệch (điểm -3, không dương), -/C gap, G/G khớp
    length, matches, mismatches, gaps, identity, similarity = protein_stats("AC-G", "AGCG", TINY)
    assert (length, matches, mismatches, gaps) == (4, 2, 1, 1)
    assert identity == pytest.approx(0.5)
    assert similarity == pytest.approx(0.5)


def test_stats_positive_mismatch_counts_as_similar():
    # E/K lệch nhưng điểm +1 -> tính vào similarity, không tính vào identity
    length, matches, mismatches, gaps, identity, similarity = protein_stats("EAK", "KAK", TINY)
    assert (length, matches, mismatches, gaps) == (3, 2, 1, 0)
    assert identity == pytest.approx(2 / 3)
    assert similarity == pytest.approx(1.0)


def test_stats_identical():
    length, matches, mismatches, gaps, identity, similarity = protein_stats("ACGEK", "ACGEK", TINY)
    assert (length, matches, mismatches, gaps) == (5, 5, 0, 0)
    assert identity == 1.0 and similarity == 1.0


def test_stats_counts_add_up():
    rng = random.Random(7)
    x, y = rand_protein(rng, 30), rand_protein(rng, 25)
    _, ax, ay = global_align(x, y, SYN)
    length, matches, mismatches, gaps, identity, similarity = protein_stats(ax, ay, SYN)
    assert matches + mismatches + gaps == length == len(ax)
    assert 0 <= identity <= similarity <= 1

# ================================================================ đối chiếu với Biopython (nếu có)
def test_score_agrees_with_biopython(real):
    Align = pytest.importorskip("Bio.Align")
    from Bio.Align import substitution_matrices
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.mode = "global"
    aligner.gap_score = -4          # gap tuyến tính: mở = kéo dài = -4
    rng = random.Random(2024)
    for _ in range(10):
        x = rand_protein(rng, rng.randint(20, 60))
        y = rand_protein(rng, rng.randint(20, 60))
        assert global_align(x, y, real, gap=-4)[0] == pytest.approx(aligner.score(x, y))