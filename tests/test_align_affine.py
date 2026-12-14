# kiểm thử gióng hàng affine 
import random
import sys
import pytest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from align_affine import global_align_affine, alignment_score

AA = "ARWS"
_V = {('A','A'):4,('R','R'):5,('W','W'):11,('S','S'):4,('A','R'):-1,
      ('A','W'):-3,('A','S'):1,('R','W'):-3,('R','S'):-1,('W','S'):-3}
SUB = {a: {} for a in AA}
for (x, y), s in _V.items():
    SUB[x][y] = s 
    SUB[y][x] = s

def _linear(a, b, g=-4):
    D = [[0]*(len(b)+1) for _ in range(len(a)+1)]
    for i in range(len(a)+1): D[i][0] = i*g
    for j in range(len(b)+1): D[0][j] = j*g
    for i in range(1, len(a)+1):
        for j in range(1, len(b)+1):
            D[i][j] = max(D[i-1][j-1]+SUB[a[i-1]][b[j-1]], D[i-1][j]+g, D[i][j-1]+g)
    return D[-1][-1]

def test_open_equals_extend_is_linear():
    rnd = random.Random(1)
    for _ in range(200):
        a = "".join(rnd.choices(AA, k=rnd.randint(1, 10)))
        b = "".join(rnd.choices(AA, k=rnd.randint(1, 10)))
        s, A, B = global_align_affine(a, b, SUB, -4, -4)
        assert s == _linear(a, b)
        assert A.replace("-", "") == a and B.replace("-", "") == b

def test_leading_gaps_are_penalised():
    s, A, B = global_align_affine("A", "AAAA", SUB, -12, -4)
    assert s == 4 - 12 - 4 - 4

def test_hand_example_flips_with_gap_open():
    assert global_align_affine("ARWA", "ASRA", SUB, -4, -4)[0] == 5
    s, A, B = global_align_affine("ARWA", "ASRA", SUB, -12, -4)
    assert (s, A, B) == (4, "ARWA", "ASRA")

def test_score_recomputed_from_alignment():
    s, A, B = global_align_affine("ARWSARW", "ARSARRW", SUB, -12, -4)
    assert s == alignment_score(A, B, SUB, -12, -4)

# test cho TEM-125 
# đoạn 10 aa quanh vị trí 162-163
_R = "RLDSWEPN"
_ROWS = {
    'R': [5, -2, -2, -1, -3, 0, -2, 0], 'L': [-2, 4, -4, -2, -2, -3, -3, -3],
    'D': [-2, -4, 6, 0, -4, 2, -1, 1],  'S': [-1, -2, 0, 4, -3, 0, -1, 1],
    'W': [-3, -2, -4, -3, 11, -3, -4, -4], 'E': [0, -3, 2, 0, -3, 5, -1, 0],
    'P': [-2, -3, -1, -1, -4, -1, 7, -2], 'N': [0, -3, 1, 1, -4, 0, -2, 6],
}
B62_SUB = {a: dict(zip(_R, v)) for a, v in _ROWS.items()}
TEM1_WIN, TEM125_WIN = "RLDRWEPELN", "RLDSREPELN"


def _count(A, B):
    gaps = A.count("-") + B.count("-")
    mism = sum(1 for x, y in zip(A, B) if x != "-" and y != "-" and x != y)
    return gaps, mism


def test_tem125_window_linear_gives_two_gaps():
    """Gap tuyến tính (open = extend = -4): hai gap lẻ (39) thắng hai mismatch (38)."""
    s, A, B = global_align_affine(TEM1_WIN, TEM125_WIN, B62_SUB, -4, -4)
    assert s == 39
    assert _count(A, B) == (2, 0)           # RLD-RWEPELN / RLDSR-EPELN: 2 gap, R162 ghép nhầm với R163


@pytest.mark.parametrize("gap_open", [-5, -8, -12])
def test_tem125_window_affine_gives_two_mismatches(gap_open):
    """Affine (open <= -5): đúng 2 mismatch (R162S, W163R), không gap — khớp đáp án DNA."""
    s, A, B = global_align_affine(TEM1_WIN, TEM125_WIN, B62_SUB, gap_open, -4)
    assert (A, B) == (TEM1_WIN, TEM125_WIN)
    assert _count(A, B) == (0, 2)
    assert s == 38


# ---------- 3) TEM-125 thật (cả 286 aa) nếu có dữ liệu trong repo ----------
ROOT = Path(__file__).resolve().parents[1]


def _read_blosum(path):
    lines = [l.split() for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    cols = lines[0]
    return {r[0]: {c: int(v) for c, v in zip(cols, r[1:])} for r in lines[1:]}


def _read_fasta_dict(path):
    out, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in out.items()}


@pytest.mark.skipif(not ((ROOT / "results/proteins.fasta").exists() and (ROOT / "data/blosum62.txt").exists()),
                    reason="cần results/proteins.fasta và data/blosum62.txt")
def test_tem125_real_full_length():
    prot = _read_fasta_dict(ROOT / "results/proteins.fasta")
    if "TEM-1" not in prot or "TEM-125" not in prot:
        pytest.skip("proteins.fasta không có TEM-1/TEM-125 với tên này")
    blosum = _read_blosum(ROOT / "data/blosum62.txt")
    s, A, B = global_align_affine(prot["TEM-1"], prot["TEM-125"], blosum, -12, -4)
    gaps, mism = _count(A, B)
    assert gaps == 0 and mism == 5          # 5 missense từ DNA: F14L, M67L, R162S, W163R, N272D
    s2, A2, B2 = global_align_affine(prot["TEM-1"], prot["TEM-125"], blosum, -4, -4)
    assert _count(A2, B2)[0] == 2           # tuyến tính: 2 gap -> đây là lý do cần affine