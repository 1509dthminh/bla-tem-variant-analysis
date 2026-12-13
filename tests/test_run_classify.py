import csv
import pytest

from run_classify import classify_real_data, write_mutations_protein_csv

EXPECTED_FIELDS = [
    "variant",
    "aa_position",
    "codon_old",
    "codon_new",
    "aa_old",
    "aa_new",
    "type",
    "dna_position",
    "length",
]


def test_classify_real_data_on_repo_data():
    rows = classify_real_data()

    assert len(rows) > 0
    variants = {r["variant"] for r in rows}
    assert {"TEM-2", "TEM-3", "TEM-4"}.issubset(variants)
    assert len(variants) >= 230
    for row in rows:
        assert list(row.keys()) or True
        assert set(row.keys()) == set(EXPECTED_FIELDS)

    # TEM-2: C109A -> codon 37 (CAG -> AAG, Q -> K, missense)
    tem2_missense = [r for r in rows if r["variant"] == "TEM-2" and r["type"] == "missense"]
    assert len(tem2_missense) == 1
    assert tem2_missense[0]["aa_position"] == 37
    assert (tem2_missense[0]["aa_old"], tem2_missense[0]["aa_new"]) == ("Q", "K")


def test_classify_real_data_raises_when_protein_mismatch_in_strict_mode(tmp_path):
    (tmp_path / "data" / "clean").mkdir(parents=True)
    (tmp_path / "results").mkdir(parents=True)

    (tmp_path / "data" / "clean" / "TEM-1.fasta").write_text(
        ">TEM-1\nATGAGTCGTGAGTAA\n", encoding="utf-8"
    )
    (tmp_path / "results" / "mutations_dna.csv").write_text(
        "variant,position,ref,alt,type,length\n"
        "TEM-2,10,G,A,substitution,1\n",
        encoding="utf-8",
    )
    # Protein thật phải là MSRK, cố tình ghi sai thành MSRE
    (tmp_path / "results" / "proteins.fasta").write_text(
        ">TEM-1\nMSRE\n>TEM-2\nMSRE\n", encoding="utf-8"
    )

    with pytest.raises(ValueError, match="TEM-2"):
        classify_real_data(project_dir=tmp_path, strict=True)

    rows = classify_real_data(project_dir=tmp_path)
    assert len(rows) == 1
    assert rows[0]["variant"] == "TEM-2"


def test_write_mutations_protein_csv(tmp_path):
    rows = [
        {
            "variant": "TEM-2",
            "aa_position": 37,
            "codon_old": "CAG",
            "codon_new": "AAG",
            "aa_old": "Q",
            "aa_new": "K",
            "type": "missense",
            "dna_position": "109",
            "length": 1,
        }
    ]

    output_path = write_mutations_protein_csv(rows, project_dir=tmp_path)

    assert output_path == tmp_path / "results" / "mutations_protein.csv"
    assert output_path.exists()

    with output_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == EXPECTED_FIELDS
        saved = list(reader)

    assert len(saved) == 1
    assert saved[0]["variant"] == "TEM-2"
    assert saved[0]["aa_position"] == "37"
    assert saved[0]["aa_old"] == "Q"
    assert saved[0]["aa_new"] == "K"
    assert saved[0]["type"] == "missense"


def test_classify_real_data_numeric_sort_and_protein_header_description(tmp_path):
    (tmp_path / "data" / "clean").mkdir(parents=True)
    (tmp_path / "results").mkdir(parents=True)

    (tmp_path / "data" / "clean" / "TEM-1.fasta").write_text(
        ">TEM-1\nATGAGTCGTGAGTAA\n", encoding="utf-8"
    )
    (tmp_path / "results" / "mutations_dna.csv").write_text(
        "variant,position,ref,alt,type,length\n"
        "TEM-10,10,G,A,substitution,1\n"
        "TEM-2,10,G,A,substitution,1\n",
        encoding="utf-8",
    )
    (tmp_path / "results" / "proteins.fasta").write_text(
        ">TEM-1 reference\nMSRE\n"
        ">TEM-10 extended-spectrum\nMSRK\n"
        ">TEM-2 broad-spectrum\nMSRK\n",
        encoding="utf-8",
    )

    rows = classify_real_data(project_dir=tmp_path)
    assert [r["variant"] for r in rows] == ["TEM-2", "TEM-10"]


def test_generate_mutations_dna_numeric_sort_and_skips_invalid_bases(tmp_path):
    from main import generate_mutations_dna_csv

    clean_dir = tmp_path / "data" / "clean"
    clean_dir.mkdir(parents=True)

    (clean_dir / "TEM-1.fasta").write_text(">TEM-1\nATGAGTCGTGAGTAA\n", encoding="utf-8")
    (clean_dir / "TEM-10.fasta").write_text(">TEM-10\nATGAGTCGTAAGTAA\n", encoding="utf-8")
    (clean_dir / "TEM-2.fasta").write_text(">TEM-2\nATGAGTCGTAAGTAA\n", encoding="utf-8")
    (clean_dir / "TEM-99.fasta").write_text(">TEM-99\nATGAGTCGTNAGTAA\n", encoding="utf-8")

    out_path = generate_mutations_dna_csv(project_dir=tmp_path)
    with out_path.open("r", encoding="utf-8", newline="") as f:
        saved = list(csv.DictReader(f))

    assert [r["variant"] for r in saved] == ["TEM-2", "TEM-10"]


def test_generate_reference_mutations_csv(tmp_path):
    from main import generate_reference_mutations_csv

    gb_dir = tmp_path / "data" / "raw" / "gb"
    gb_dir.mkdir(parents=True)
    (gb_dir / "TEM-1.gb").write_text(
        'FEATURES             Location/Qualifiers\n'
        '     CDS             1..18\n'
        '                     /translation="MSIQHF"\n',
        encoding="utf-8",
    )
    (gb_dir / "NG_050234.1_TEM-2.gb").write_text(
        'FEATURES             Location/Qualifiers\n'
        '     CDS             1..18\n'
        '                     /translation="MSIKHF"\n',
        encoding="utf-8",
    )
    (gb_dir / "NG_050239.1_TEM-239.gb").write_text(
        'FEATURES             Location/Qualifiers\n'
        '     CDS             1..21\n'
        '                     /translation="MSIQYYF"\n',
        encoding="utf-8",
    )

    out_path = generate_reference_mutations_csv(project_dir=tmp_path)

    assert out_path == tmp_path / "results" / "reference_mutations.csv"
    with out_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == ["variant", "aa_position", "aa_old", "aa_new"]
        saved = list(reader)

    assert saved == [
        {"variant": "TEM-2", "aa_position": "4", "aa_old": "Q", "aa_new": "K"},
        {"variant": "TEM-239", "aa_position": "5", "aa_old": "H", "aa_new": "YY"},
    ]

