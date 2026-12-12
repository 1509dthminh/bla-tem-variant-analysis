import csv
import pytest
import summarize_results as sr

FASTA = ">TEM-1\nAAA\n>TEM-2\nAAA\n>TEM-3\nAAA\n>TEM-9\nAAA\n"

DNA = [  # variant, position, ref, alt, type, length
    dict(variant="TEM-2", position="18", ref="T", alt="C", type="substitution", length="1"),
    dict(variant="TEM-2", position="109", ref="C", alt="A", type="substitution", length="1"),
    dict(variant="TEM-3", position="109", ref="C", alt="A", type="substitution", length="1"),
    dict(variant="TEM-9", position="300", ref="-", alt="GGG", type="insertion", length="3"),
]
PROT = [
    dict(variant="TEM-2", aa_position="6", aa_old="F", aa_new="F", type="synonymous"),
    dict(variant="TEM-2", aa_position="37", aa_old="Q", aa_new="K", type="missense"),
    dict(variant="TEM-3", aa_position="37", aa_old="Q", aa_new="K", type="missense"),
    dict(variant="TEM-9", aa_position="100", aa_old="-", aa_new="G", type="inframe_insertion"),
]
CMP = [
    dict(variant="TEM-2", length="286", mismatches="1", gaps="0", identity="0.996503", similarity="1.0", n_missense="1"),
    dict(variant="TEM-3", length="286", mismatches="1", gaps="0", identity="0.996503", similarity="1.0", n_missense="1"),
    dict(variant="TEM-9", length="287", mismatches="0", gaps="1", identity="0.9895", similarity="0.99", n_missense="0"),
]


def names():
    return ["TEM-1", "TEM-2", "TEM-3", "TEM-9"]


def with_(rows, i, **kw):
    out = [dict(r) for r in rows]
    out[i].update(kw)
    return out


def test_mean():
    assert sr.mean([1, 2, 3]) == 2
    with pytest.raises(ValueError):
        sr.mean([])


def test_count_by():
    assert sr.count_by(DNA, "type") == {"substitution": 3, "insertion": 1}


def test_read_fasta_names(tmp_path):
    p = tmp_path / "p.fasta"
    p.write_text(FASTA)
    assert sr.read_fasta_names(str(p)) == names()


def test_read_csv_rows_missing_column(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError, match="thiếu cột"):
        sr.read_csv_rows(str(p), ["a", "c"])


def test_read_csv_rows_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        sr.read_csv_rows(str(tmp_path / "nope.csv"))


def test_compute_summary_five_numbers():
    s = {m: v for m, v, _ in sr.compute_summary(names(), "TEM-1", DNA, PROT, CMP)}
    assert s["n_variants"] == 3                      # không tính TEM-1
    assert s["n_dna_mutations"] == 4
    assert s["n_missense"] == 2
    assert s["mean_identity"] == pytest.approx((0.996503 * 2 + 0.9895) / 3, abs=1e-6)
    assert s["most_different_variant"] == "TEM-9"
    assert s["n_variants_with_indel"] == 1


def test_compute_summary_notes_ties():
    cmp_ = with_(CMP, 1, identity="0.9895")           # TEM-3 và TEM-9 cùng identity thấp nhất
    note = [n for m, _, n in sr.compute_summary(names(), "TEM-1", DNA, PROT, cmp_)
            if m == "most_different_variant"][0]
    assert "2 biến thể cùng giá trị" in note


# --- kiểm tra 1
def test_check1_ok():
    assert sr.check_row_count(CMP, names(), "TEM-1")["ok"]


def test_check1_missing_and_extra_and_duplicate():
    r = sr.check_row_count(CMP[:2] + [dict(CMP[0], variant="TEM-X")], names(), "TEM-1")
    text = " ".join(r["details"])
    assert not r["ok"]
    assert "TEM-9" in text and "thiếu" in text
    assert "TEM-X" in text and "không có trong proteins.fasta" in text
    r2 = sr.check_row_count(CMP + [CMP[0]], names(), "TEM-1")
    assert any("2 lần" in d for d in r2["details"])


def test_check1_ref_missing_from_fasta():
    r = sr.check_row_count(CMP, ["TEM-2", "TEM-3", "TEM-9"], "TEM-1")
    assert not r["ok"]


# --- kiểm tra 2
def test_check2_ok():
    assert sr.check_missense_total(CMP, PROT)["ok"]


def test_check2_names_the_wrong_variant():
    r = sr.check_missense_total(with_(CMP, 1, n_missense="2"), PROT)
    assert not r["ok"]
    assert len(r["details"]) == 1 and r["details"][0].startswith("TEM-3")


def test_check2_variant_only_in_protein_table():
    r = sr.check_missense_total(CMP[:1], PROT)
    assert not r["ok"]
    assert any("TEM-3" in d for d in r["details"])


# --- kiểm tra 3
def test_check3_ok_and_excludes_indel():
    r = sr.check_mismatches_vs_missense(CMP, DNA, PROT)
    assert r["ok"]
    assert r["n_checked"] == 2                         # TEM-9 (chèn) bị loại
    assert "loại 1" in r["note"]


def test_check3_detects_mismatch():
    r = sr.check_mismatches_vs_missense(with_(CMP, 0, mismatches="2"), DNA, PROT)
    assert not r["ok"] and r["details"][0].startswith("TEM-2")


def test_check3_detects_unexpected_gap():
    r = sr.check_mismatches_vs_missense(with_(CMP, 0, gaps="1"), DNA, PROT)
    assert not r["ok"]


def test_check3_excludes_nonsense():
    prot = with_(PROT, 2, type="nonsense")             # TEM-3 vô nghĩa -> loại
    r = sr.check_mismatches_vs_missense(with_(CMP, 1, mismatches="40"), DNA, prot)
    assert r["ok"] and r["n_checked"] == 1


# --- ghi file + chạy toàn bộ
def write(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def make_results(tmp_path, cmp_rows=CMP):
    d = tmp_path / "results"
    d.mkdir()
    (d / "proteins.fasta").write_text(FASTA)
    write(d / "mutations_dna.csv", DNA, sr.DNA_COLS)
    write(d / "mutations_protein.csv", PROT, sr.PROT_COLS)
    write(d / "protein_compare.csv", cmp_rows, sr.CMP_COLS)
    return d


def test_main_pass_writes_summary(tmp_path, capsys):
    d = make_results(tmp_path)
    assert sr.main(["--results", str(d)]) == 0
    rows = list(csv.DictReader(open(d / "summary.csv")))
    assert rows[0]["metric"] == "n_variants" and rows[0]["value"] == "3"
    assert "[PASS]" in capsys.readouterr().out


def test_main_fail_returns_1(tmp_path, capsys):
    d = make_results(tmp_path, with_(CMP, 0, n_missense="5"))
    assert sr.main(["--results", str(d)]) == 1
    out = capsys.readouterr().out
    assert "[FAIL]" in out and "TEM-2" in out