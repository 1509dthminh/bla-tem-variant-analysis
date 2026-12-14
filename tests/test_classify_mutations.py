import random
import sys
from pathlib import Path
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from classify_mutations import (
    load_mutations_csv, codon_of, get_codon, group_by_codon,
    classify_codon_change, classify_indel, merge_nearby_indels,
    classify_variant, apply_mutations, verify_against_protein,
)
CDS = "ATG" "AGT" "CGT" "GAG" "GGT" "CTG" "AAA" "GCT" "TGG" "CAC" "ACC" "GAA" "TAA"
PROTEIN = "MSREGLKAWHTE"  #dịch đến trước stop

def sub(pos, ref, alt):
    return {"position": pos, "ref": ref, "alt": alt, "type": "substitution", "length": 1}
def dele(pos, ref):
    return {"position": pos, "ref": ref, "alt": "", "type": "deletion", "length": len(ref)}
def ins(pos, alt):
    return {"position": pos, "ref": "", "alt": alt, "type": "insertion", "length": len(alt)}

def test_cds_fixture_is_consistent():
    assert len(CDS) == 39
    assert get_codon(CDS, 4) == "GAG"
def test_load_mutations_csv(tmp_path):
    f = tmp_path / "m.csv"
    f.write_text(
        "variant,position,ref,alt,type,length\n"
        "TEM-2,10,G,A,substitution,1\n"
        "TEM-2,20,A,G,substitution,1\n"
        "TEM-3,5,TG,,deletion,2\n",
        encoding="utf-8",
    )
    r = load_mutations_csv(str(f))
    assert set(r) == {"TEM-2", "TEM-3"}
    assert len(r["TEM-2"]) == 2
    m = r["TEM-3"][0]
    assert m["position"] == 5 and isinstance(m["position"], int)
    assert m["length"] == 2 and isinstance(m["length"], int)
    assert m["alt"] == "" and m["type"] == "deletion"
#==codon of/get codon
@pytest.mark.parametrize("pos,expected", [
    (1, 1), (2, 1), (3, 1), (4, 2), (9, 3), (10, 4), (12, 4), (13, 5), (27, 9), (37, 13), (39, 13),
])
def test_codon_of(pos, expected):
    assert codon_of(pos)[0] == expected

@pytest.mark.parametrize("pos", [0, -1, -5])
def test_codon_of_invalid(pos):
    with pytest.raises(ValueError):
        codon_of(pos)

def test_get_codon():
    assert get_codon(CDS, 1) == "ATG"
    assert get_codon(CDS, 4) == "GAG"
    assert get_codon(CDS, 13) == "TAA"

@pytest.mark.parametrize("k", [0, -1, 14, 100])      # CDS có đúng 13 codon
def test_get_codon_out_of_range(k):
    with pytest.raises(ValueError):
        get_codon(CDS, k)

#===group by codon
def test_group_by_codon():
    subs = [sub(10, "G", "A"), sub(1, "A", "G"), sub(12, "G", "A")]
    g = group_by_codon(subs)
    assert set(g) == {1, 4}
    assert len(g[4]) == 2 and len(g[1]) == 1

def test_group_by_codon_empty():
    assert group_by_codon([]) == {}

#===clasify codon change
def test_missense_E_to_K():
    r = classify_codon_change(CDS, 4, [sub(10, "G", "A")])      # GAG -> AAG
    assert (r["codon_old"], r["codon_new"]) == ("GAG", "AAG")
    assert (r["aa_old"], r["aa_new"]) == ("E", "K")
    assert r["type"] == "missense"
    assert r["aa_position"] == 4 and r["length"] == 1
    assert r["dna_position"] == "10"


def test_synonymous_single():
    r = classify_codon_change(CDS, 3, [sub(9, "T", "C")])       # CGT -> CGC (Arg)
    assert r["type"] == "synonymous" and r["aa_old"] == r["aa_new"] == "R"


def test_two_subs_same_codon_give_one_row_synonymous():
    # CTG -> TTA (Leu -> Leu): hai thay thế nhưng chỉ MỘT dòng, đồng nghĩa
    r = classify_codon_change(CDS, 6, [sub(16, "C", "T"), sub(18, "G", "A")])
    assert r["codon_new"] == "TTA"
    assert r["type"] == "synonymous"
    assert r["length"] == 2
    assert r["dna_position"] == "16;18"
def test_two_subs_same_codon_missense_is_judged_on_codon_not_each_base():
    # GAG -> AAA (E -> K) bằng hai thay thế
    r = classify_codon_change(CDS, 4, [sub(10, "G", "A"), sub(12, "G", "A")])
    assert r["codon_new"] == "AAA" and r["type"] == "missense"
def test_nonsense():
    r = classify_codon_change(CDS, 9, [sub(27, "G", "A")])      # TGG -> TGA
    assert r["aa_old"] == "W" and r["aa_new"] == "*"
    assert r["type"] == "nonsense"

def test_stop_lost():
    r = classify_codon_change(CDS, 13, [sub(37, "T", "C")])     # TAA -> CAA
    assert r["aa_old"] == "*" and r["aa_new"] == "Q"
    assert r["type"] == "stop_lost"

def test_start_lost():
    r = classify_codon_change(CDS, 1, [sub(1, "A", "G")])       # ATG -> GTG
    assert r["type"] == "start_lost"
    assert r["codon_new"] == "GTG"

def test_ref_mismatch_raises():
    with pytest.raises(ValueError):
        classify_codon_change(CDS, 4, [sub(10, "A", "T")])      # base thật là G

def test_classify_codon_change_does_not_mutate_input():
    s = [sub(10, "G", "A")]
    classify_codon_change(CDS, 4, s)
    assert s == [sub(10, "G", "A")]


# ---------------------------------------------------------------- classify_indel
def test_inframe_deletion():
    r = classify_indel(dele(10, "GAG"))
    assert r["type"] == "inframe_deletion"
    assert r["aa_position"] == 4 and r["length"] == 3


def test_frameshift_deletion():
    r = classify_indel(dele(10, "G"))
    assert r["type"] == "frameshift"


def test_inframe_insertion():
    r = classify_indel(ins(9, "AAA"))
    assert r["type"] == "inframe_insertion"
    assert r["aa_position"] == 4        # chèn sau base 9 -> base mới nằm ở base 10 (codon 4)


def test_frameshift_insertion():
    assert classify_indel(ins(9, "A"))["type"] == "frameshift"
    assert classify_indel(ins(9, "AAAA"))["type"] == "frameshift"


def test_insertion_at_start():
    r = classify_indel(ins(0, "A"))
    assert r["aa_position"] == 1


def test_indel_row_has_same_keys_as_codon_row_and_str_dna_position():
    a = classify_indel(dele(10, "G"))
    b = classify_codon_change(CDS, 4, [sub(10, "G", "A")])
    assert set(a) == set(b)
    assert a["dna_position"] == "10" and isinstance(a["dna_position"], str)
    assert (a["codon_old"], a["codon_new"], a["aa_old"], a["aa_new"]) == ("", "", "", "")


# ---------------------------------------------------------------- merge_nearby_indels
def test_merge_split_deletion_pieces():
    # lát cắt thực tế: một xóa 3 base bị tách thành 59(len 2) + 62(len 1)
    pieces = [dele(59, "AB"), dele(62, "C")]
    out = merge_nearby_indels(pieces)
    assert len(out) == 1
    assert out[0]["position"] == 59 and out[0]["length"] == 3
    assert classify_indel(out[0])["type"] == "inframe_deletion"


def test_merge_adjacent_deletions():
    out = merge_nearby_indels([dele(10, "G"), dele(11, "A")])
    assert len(out) == 1 and out[0]["length"] == 2


def test_far_deletions_not_merged():
    out = merge_nearby_indels([dele(10, "G"), dele(100, "A")])
    assert len(out) == 2


def test_different_types_not_merged():
    out = merge_nearby_indels([dele(10, "G"), ins(10, "A")])
    assert len(out) == 2


def test_merge_unsorted_input_and_empty():
    assert merge_nearby_indels([]) == []
    out = merge_nearby_indels([dele(62, "C"), dele(59, "AB")])
    assert len(out) == 1 and out[0]["position"] == 59


def test_merge_does_not_leak_or_change_inputs():
    pieces = [dele(59, "AB"), dele(62, "C")]
    out = merge_nearby_indels(pieces)
    assert all("_end" not in m for m in out)
    assert pieces[0]["length"] == 2 and pieces[1]["length"] == 1
    assert all("_end" not in m for m in pieces)

# ---------------------------------------------------------------- classify_variant
def test_classify_variant_mixed_sorted_and_named():
    muts = [
        dele(25, "TGG"),                               # codon 9, inframe
        sub(16, "C", "T"), sub(18, "G", "A"),          # codon 6, đồng nghĩa (1 dòng)
        sub(10, "G", "A"),                             # codon 4, missense
    ]
    rows = classify_variant(CDS, muts, "TEM-X")
    assert [r["aa_position"] for r in rows] == [4, 6, 9]
    assert [r["type"] for r in rows] == ["missense", "synonymous", "inframe_deletion"]
    assert all(r["variant"] == "TEM-X" for r in rows)

def test_classify_variant_no_mutations():
    assert classify_variant(CDS, [], "TEM-1") == []


# ---------------------------------------------------------------- apply_mutations
def test_apply_substitution():
    assert apply_mutations(CDS, [sub(10, "G", "A")]) == CDS[:9] + "A" + CDS[10:]

def test_apply_deletion():
    out = apply_mutations(CDS, [dele(10, "GAG")])
    assert out == CDS[:9] + CDS[12:]

def test_apply_insertion_middle_and_start():
    assert apply_mutations(CDS, [ins(9, "TTT")]) == CDS[:9] + "TTT" + CDS[9:]
    assert apply_mutations(CDS, [ins(0, "C")]) == "C" + CDS

def test_apply_multiple_in_any_order_gives_same_result():
    muts = [sub(10, "G", "A"), dele(25, "TGG"), ins(30, "CC")]
    a = apply_mutations(CDS, muts)
    b = apply_mutations(CDS, list(reversed(muts)))
    assert a == b
    assert len(a) == len(CDS) - 3 + 2

def test_apply_insertion_and_deletion_same_position():
    # chèn sau base 12 và xóa từ base 12: chèn phải áp trước (vị trí lớn -> nhỏ, chèn trước)
    out = apply_mutations(CDS, [dele(12, "G"), ins(12, "T")])
    assert out == CDS[:11] + "T" + CDS[12:]   # G (base 12) mất, T chèn vào chỗ đó
    assert len(out) == len(CDS)

def test_apply_ref_mismatch_raises():
    with pytest.raises(ValueError):
        apply_mutations(CDS, [sub(10, "A", "T")])
    with pytest.raises(ValueError):
        apply_mutations(CDS, [dele(10, "AAA")])

def test_apply_does_not_change_input_string():
    before = CDS
    apply_mutations(CDS, [sub(10, "G", "A")])
    assert CDS == before

# ---------------------------------------------------------------- verify_against_protein
def test_verify_true_for_correct_protein():
    muts = [sub(10, "G", "A")]                                   # E4K
    assert verify_against_protein(CDS, muts, "MSRKGLKAWHTE") is True

def test_verify_false_for_wrong_protein():
    muts = [sub(10, "G", "A")]
    assert verify_against_protein(CDS, muts, PROTEIN) is False   # protein gốc, chưa đổi

def test_verify_no_mutation_matches_reference_protein():
    assert verify_against_protein(CDS, [], PROTEIN) is True

def test_verify_inframe_deletion():
    muts = [dele(10, "GAG")]                                     # mất E4
    assert verify_against_protein(CDS, muts, "MSRGLKAWHTE") is True

def test_verify_nonsense_truncates():
    muts = [sub(27, "G", "A")]                                   # W9 -> stop
    assert verify_against_protein(CDS, muts, "MSREGLKA") is True
    assert verify_against_protein(CDS, muts, PROTEIN) is False

def test_verify_frameshift_matches_own_translation():
    muts = [dele(10, "G")]                                       # AGE... lệch khung
    shifted = apply_mutations(CDS, muts)
    # dịch tay: ATG AGT CGT AGG GTC TGA -> M S R R V (dừng ở TGA)
    assert shifted.startswith("ATGAGTCGTAGGGTCTGA")
    assert verify_against_protein(CDS, muts, "MSRRV") is True