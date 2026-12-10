import csv
from pathlib import Path
import pytest

from identity_matrix import (
    build_alignment_identity_matrix,
    build_hamming_identity_matrix,
    compare_hamming_vs_alignment,
    hamming_distance,
    hamming_identity,
    main as identity_main,
    write_identity_matrix_csv,
)
from protein_align import load_blosum62


@pytest.fixture(scope="module")
def blosum62():
    blosum_path = Path(__file__).resolve().parent.parent / "data" / "blosum62.txt"
    return load_blosum62(str(blosum_path))


def test_hamming_distance_and_identity_valid():
    assert hamming_distance("MSIQH", "MSIQH") == 0
    assert hamming_identity("MSIQH", "MSIQH") == 1.0

    assert hamming_distance("MSIQH", "MSIKH") == 1
    assert hamming_identity("MSIQH", "MSIKH") == pytest.approx(0.8)

    assert hamming_distance("AAAA", "TTTT") == 4
    assert hamming_identity("AAAA", "TTTT") == 0.0


@pytest.mark.parametrize(
    "seq1,seq2",
    [
        ("MSIQ", "MSIQH"),   # lệch độ dài
        ("MSI-H", "MSIQH"),  # chứa gap '-'
        ("", ""),            # chuỗi rỗng
        ("MSIQX", "MSIQH"),  # ký tự không thuộc 20 aa chuẩn
    ],
)
def test_hamming_invalid_inputs_raise(seq1, seq2):
    with pytest.raises(ValueError):
        hamming_distance(seq1, seq2)
    with pytest.raises(ValueError):
        hamming_identity(seq1, seq2)


def test_hamming_and_alignment_matrices_properties(blosum62):
    proteins = {
        "P1": "MSIQHFRVAL",
        "P2": "MSIKHFRVAL",  # khác 1/10 aa -> 0.9
        "P3": "MSIKHFRVAA",  # khác P1 2/10 aa -> 0.8, khác P2 1/10 aa -> 0.9
    }
    names = ["P1", "P2", "P3"]

    h_mat = build_hamming_identity_matrix(names, proteins)
    a_mat = build_alignment_identity_matrix(names, proteins, blosum62, gap=-4)

    assert h_mat == a_mat
    for i in range(3):
        assert a_mat[i][i] == 1.0
        for j in range(3):
            assert a_mat[i][j] == a_mat[j][i]
            assert 0.0 <= a_mat[i][j] <= 1.0

    assert a_mat[0][1] == 0.9
    assert a_mat[0][2] == 0.8
    assert a_mat[1][2] == 0.9

    comp = compare_hamming_vs_alignment(names, proteins, a_mat)
    assert comp["total_same_len_pairs"] == 3
    assert comp["exact_matches"] == 3
    assert comp["diffs"] == []


def test_unequal_length_works_with_alignment_but_fails_with_hamming(blosum62):
    proteins = {
        "P1": "MSIQHFRVAL",
        "P_DEL": "MSIQFRVAL",  # mất 'H' ở giữa (9 aa)
    }
    names = ["P1", "P_DEL"]

    with pytest.raises(ValueError):
        build_hamming_identity_matrix(names, proteins)

    a_mat = build_alignment_identity_matrix(names, proteins, blosum62, gap=-4)
    assert a_mat[0][0] == 1.0
    assert a_mat[1][1] == 1.0
    assert a_mat[0][1] == a_mat[1][0]
    assert a_mat[0][1] == pytest.approx(0.9)


def test_write_csv_and_main_end_to_end(tmp_path):
    blosum_src = Path(__file__).resolve().parent.parent / "data" / "blosum62.txt"
    (tmp_path / "data").mkdir()
    (tmp_path / "results").mkdir()
    (tmp_path / "data" / "blosum62.txt").write_text(
        blosum_src.read_text(encoding="utf-8"), encoding="utf-8"
    )
    (tmp_path / "results" / "proteins.fasta").write_text(
        ">TEM-1\nMSIQHFRVAL\n>TEM-10\nMSIKHFRVAA\n>TEM-2\nMSIKHFRVAL\n",
        encoding="utf-8",
    )

    out_csv = identity_main(
        project_dir=tmp_path,
        sample_names=["TEM-10", "TEM-1", "TEM-2"],
    )
    assert out_csv == tmp_path / "results" / "protein_identity.csv"

    with out_csv.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))

    assert rows[0] == ["variant", "TEM-1", "TEM-2", "TEM-10"]
    assert [r[0] for r in rows[1:]] == ["TEM-1", "TEM-2", "TEM-10"]
    assert float(rows[1][1]) == 1.0
    assert float(rows[1][2]) == 0.9
    assert float(rows[2][1]) == 0.9

    with pytest.raises(ValueError):
        write_identity_matrix_csv(["A", "B"], [[1.0]], tmp_path / "bad.csv")
