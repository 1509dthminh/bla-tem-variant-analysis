import csv
from pathlib import Path
import pytest

from family_identity import VS_TEM1_FIELDS, run_family_identity


def test_run_family_identity_writes_matrix_and_vs_tem1(tmp_path):
    blosum_src = Path(__file__).resolve().parent.parent / "data" / "blosum62.txt"
    (tmp_path / "data" / "raw").mkdir(parents=True)
    (tmp_path / "results").mkdir()
    (tmp_path / "data" / "blosum62.txt").write_text(
        blosum_src.read_text(encoding="utf-8"), encoding="utf-8"
    )
    (tmp_path / "data" / "raw" / "accession_homologs.txt").write_text(
        "# accession name class note\n"
        "ACC1 SHV-1 A note\n"
        "ACC2 OXA-48 D note\n",
        encoding="utf-8",
    )
    (tmp_path / "results" / "family_proteins.fasta").write_text(
        ">TEM-1\nMSIQHFRVAL\n"
        ">SHV-1 ACC1\nMSIKHFRVAL\n"
        ">OXA-48 ACC2\nAAAAHFRVAA\n",
        encoding="utf-8",
    )

    id_csv, vs_csv = run_family_identity(tmp_path)

    with id_csv.open("r", encoding="utf-8", newline="") as f:
        mat_rows = list(csv.reader(f))
    assert mat_rows[0] == ["variant", "TEM-1", "SHV-1", "OXA-48"]
    assert [r[0] for r in mat_rows[1:]] == ["TEM-1", "SHV-1", "OXA-48"]
    assert float(mat_rows[1][1]) == 1.0
    assert float(mat_rows[1][2]) == 0.9
    assert float(mat_rows[2][1]) == 0.9

    with vs_csv.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == VS_TEM1_FIELDS
        vs_rows = list(reader)

    assert len(vs_rows) == 3
    assert vs_rows[0] == {
        "name": "TEM-1",
        "class": "A",
        "length_aa": "10",
        "identity_vs_TEM-1": "1.0",
    }
    assert vs_rows[1] == {
        "name": "SHV-1",
        "class": "A",
        "length_aa": "10",
        "identity_vs_TEM-1": mat_rows[1][2],
    }
    assert vs_rows[2]["class"] == "D"
    assert vs_rows[2]["identity_vs_TEM-1"] == mat_rows[1][3]


def test_run_family_identity_requires_tem1(tmp_path):
    blosum_src = Path(__file__).resolve().parent.parent / "data" / "blosum62.txt"
    (tmp_path / "data" / "raw").mkdir(parents=True)
    (tmp_path / "results").mkdir()
    (tmp_path / "data" / "blosum62.txt").write_text(
        blosum_src.read_text(encoding="utf-8"), encoding="utf-8"
    )
    (tmp_path / "data" / "raw" / "accession_homologs.txt").write_text(
        "ACC1 SHV-1 A\n", encoding="utf-8"
    )
    (tmp_path / "results" / "family_proteins.fasta").write_text(
        ">SHV-1\nMSIKH\n", encoding="utf-8"
    )

    with pytest.raises(ValueError, match="TEM-1"):
        run_family_identity(tmp_path)
