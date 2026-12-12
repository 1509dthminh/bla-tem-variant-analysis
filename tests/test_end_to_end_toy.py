import pytest

from global_alignment import global_align
from call_mutations import call_mutations
from translate_orf import translate_codon
import classify_mutations as cm

REF = "ATGAGTCGTGAGGGTTAA"        


def protein_of(dna):
    """Dịch từ codon đầu tiên đến khi gặp stop (không tìm ATG), bỏ nucleotide thừa cuối."""
    out = []
    for i in range(0, len(dna) - 2, 3):
        aa = translate_codon(dna[i:i + 3])
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def run_pipeline(var):
    score, ax, ay = global_align(REF, var)
    muts = call_mutations(ax, ay, "V")
    muts = [{k: m[k] for k in ("position", "ref", "alt", "type", "length")} for m in muts]
    rows = cm.classify_variant(REF, muts, "V")
    return {"score": score, "ax": ax, "ay": ay, "muts": muts, "rows": rows,
            "rebuilt": cm.apply_mutations(REF, muts), "verified":
            cm.verify_against_protein(REF, muts, protein_of(var))}


# name, biến thể, điểm, danh sách (loại, vị trí, ref, alt) của đột biến DNA (None = không kiểm vị trí),
# danh sách codon: (aa_position, codon_old, codon_new, aa_old, aa_new, type) hoặc chỉ type, protein
CASES = [
    ("đồng nghĩa T9C", REF[:8] + "C" + REF[9:], 33,
     [("substitution", 9, "T", "C")],
     [(3, "CGT", "CGC", "R", "R", "synonymous")], "MSREG"),
    ("sai nghĩa G10A", REF[:9] + "A" + REF[10:], 33,
     [("substitution", 10, "G", "A")],
     [(4, "GAG", "AAG", "E", "K", "missense")], "MSRKG"),
    ("vô nghĩa G10T", REF[:9] + "T" + REF[10:], 33,
     [("substitution", 10, "G", "T")],
     [(4, "GAG", "TAG", "E", "*", "nonsense")], "MSR"),
    ("mất start A1G", "G" + REF[1:], 33,
     [("substitution", 1, "A", "G")],
     [(1, "ATG", "GTG", "M", "V", "start_lost")], "VSREG"),
    ("mất stop T16C", REF[:15] + "C" + REF[16:], 33,
     [("substitution", 16, "T", "C")],
     [(6, "TAA", "CAA", "*", "Q", "stop_lost")], "MSREGQ"),
    ("hai thay thế cùng codon AGT->TTT", REF[:3] + "TTT" + REF[6:], 30,
     [("substitution", 4, "A", "T"), ("substitution", 5, "G", "T")],
     [(2, "AGT", "TTT", "S", "F", "missense")], "MFREG"),
    ("xóa 3 nt", REF[:9] + REF[12:], 24,
     [("deletion", None, None, "-")], ["inframe_deletion"], "MSRG"),
    ("chèn 3 nt", REF[:9] + "AAA" + REF[9:], 30,
     [("insertion", None, "-", None)], ["inframe_insertion"], "MSRKEG"),
    ("xóa 1 nt", REF[:9] + REF[10:], 32,
     [("deletion", None, None, "-")], ["frameshift"], "MSRRV"),
    ("chèn 1 nt", REF[:9] + "A" + REF[9:], 34,
     [("insertion", None, "-", None)], ["frameshift"], "MSRRGL"),
]
IDS = [c[0] for c in CASES]


@pytest.fixture(scope="module")
def results():
    return {c[0]: run_pipeline(c[1]) for c in CASES}


def test_reference_gene_is_as_documented():
    assert len(REF) == 18 and protein_of(REF) == "MSREG"


def test_identical_variant_has_no_mutation():
    r = run_pipeline(REF)
    assert r["score"] == 36                            # 18 cột khớp x 2
    assert r["muts"] == [] and r["rows"] == []
    assert r["verified"] is True


@pytest.mark.parametrize("case", CASES, ids=IDS)
def test_alignment_score(case, results):
    assert results[case[0]]["score"] == case[2]


@pytest.mark.parametrize("case", CASES, ids=IDS)
def test_alignment_keeps_both_sequences(case, results):
    r = results[case[0]]
    assert len(r["ax"]) == len(r["ay"])
    assert r["ax"].replace("-", "") == REF
    assert r["ay"].replace("-", "") == case[1]
    assert not any(a == "-" and b == "-" for a, b in zip(r["ax"], r["ay"]))


@pytest.mark.parametrize("case", CASES, ids=IDS)
def test_called_mutations(case, results):
    got, want = results[case[0]]["muts"], case[3]
    assert [(m["type"]) for m in got] == [w[0] for w in want]
    for m, (typ, pos, ref, alt) in zip(got, want):
        if pos is not None:                            # thay thế: vị trí chắc chắn
            assert (m["position"], m["ref"], m["alt"]) == (pos, ref, alt)
        elif typ == "deletion":
            assert m["alt"] == "-" and m["length"] == len(REF) - len(case[1])
        else:
            assert m["ref"] == "-" and m["length"] == len(case[1]) - len(REF)


@pytest.mark.parametrize("case", CASES, ids=IDS)
def test_codon_classification(case, results):
    rows, want = results[case[0]]["rows"], case[4]
    assert len(rows) == len(want)
    for row, w in zip(rows, want):
        if isinstance(w, tuple):
            got = (row["aa_position"], row["codon_old"], row["codon_new"],
                   row["aa_old"], row["aa_new"], row["type"])
            assert got == w
        else:                                          # chèn/xóa: chỉ kiểm loại
            assert row["type"] == w


@pytest.mark.parametrize("case", CASES, ids=IDS)
def test_rebuild_and_verify(case, results):
    r = results[case[0]]
    assert r["rebuilt"] == case[1]                     
    assert r["verified"] is True
    assert protein_of(r["rebuilt"]) == case[5]


def test_frame_summary():
    """Chèn/xóa chia hết cho 3 giữ khung, các ca còn lại làm lệch khung."""
    types = {c[0]: c[4][0] for c in CASES if not isinstance(c[4][0], tuple)}
    assert types == {"xóa 3 nt": "inframe_deletion", "chèn 3 nt": "inframe_insertion",
                     "xóa 1 nt": "frameshift", "chèn 1 nt": "frameshift"}