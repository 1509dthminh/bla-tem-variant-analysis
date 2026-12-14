import csv
import sys
from pathlib import Path
from Bio import SeqIO
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from translate_orf import (
    check_annotation,
    find_orfs,
    find_orfs_one_frame,
    main as translate_orf_main,
    reverse_complement,
    select_longest_orf,
    translate_codon,
    translate_dna,
)


def _make_gb(locus: str, seq: str, cds_start: int, cds_end: int, protein: str, gene: str = "blaTEM", version: str | None = None) -> str:
    # Minimal valid GenBank record for SeqIO.read(..., "genbank") and check_annotation()
    ver_line = f"VERSION     {version or locus}\n"
    return (
        f"LOCUS       {locus:<16} {len(seq)} bp    DNA     linear   BCT 01-JAN-2020\n"
        f"{ver_line}"
        f"FEATURES             Location/Qualifiers\n"
        f"     CDS             {cds_start}..{cds_end}\n"
        f"                     /gene=\"{gene}\"\n"
        f"                     /codon_start=1\n"
        f"                     /transl_table=11\n"
        f"                     /translation=\"{protein}\"\n"
        f"ORIGIN\n"
        f"        1 {seq.lower()}\n"
        f"//\n"
    )


def test_translate_orf_main_reads_gb_and_full_genes_and_skips_invalid(tmp_path):
    gb_dir = tmp_path / "data" / "raw" / "gb"
    fg_dir = tmp_path / "data" / "raw" / "full_genes"
    gb_dir.mkdir(parents=True)
    fg_dir.mkdir(parents=True)

    seq = "AAAA" + "ATGAGTCGTGAGTAA" + "TTTT"  # ORF: 4..19 (1-based 5..19), protein MSRE
    (gb_dir / "TEM-1.gb").write_text(_make_gb("TEM-1", seq, 5, 19, "MSRE"), encoding="utf-8")
    (fg_dir / "TEM-1_full.fasta").write_text(f">TEM-1\n{seq}\n", encoding="utf-8")

    (gb_dir / "NG_050146.1_TEM-10.gb").write_text(
        _make_gb("NG_050146", seq, 5, 19, "MSRE", version="NG_050146.1"), encoding="utf-8"
    )
    (fg_dir / "NG_050146_1.fasta").write_text(f">NG_050146.1\n{seq}\n", encoding="utf-8")

    bad_seq = "AAAA" + "ATGAGTN" + "TTTT"
    (gb_dir / "NG_050175.1_TEM-131.gb").write_text(
        _make_gb("NG_050175", bad_seq, 5, 11, "MS", version="NG_050175.1"), encoding="utf-8"
    )
    (fg_dir / "NG_050175_1.fasta").write_text(f">NG_050175.1\n{bad_seq}\n", encoding="utf-8")

    translate_orf_main(project_dir=tmp_path)

    with (tmp_path / "results" / "orf_summary.csv").open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert [r["name"] for r in rows] == ["TEM-1", "TEM-10"]
    assert all(r["matches_cds"] == "True" for r in rows)

    proteins_text = (tmp_path / "results" / "proteins.fasta").read_text(encoding="utf-8")
    assert ">TEM-1\nMSRE\n" in proteins_text
    assert ">TEM-10\nMSRE\n" in proteins_text
    assert "TEM-131" not in proteins_text


def test_translate_orf_main_raises_when_matching_full_gene_missing(tmp_path):
    gb_dir = tmp_path / "data" / "raw" / "gb"
    fg_dir = tmp_path / "data" / "raw" / "full_genes"
    gb_dir.mkdir(parents=True)
    fg_dir.mkdir(parents=True)

    seq = "ATGAGTCGTGAGTAA"
    (gb_dir / "NG_050146.1_TEM-10.gb").write_text(
        _make_gb("NG_050146", seq, 1, 15, "MSRE"), encoding="utf-8"
    )

    with pytest.raises(FileNotFoundError, match="TEM-10"):
        translate_orf_main(project_dir=tmp_path)


@pytest.mark.parametrize(
    "codon,expected",
    [
        ("ATG", "M"),
        ("TTT", "F"),
        ("TGG", "W"),
        ("GGA", "G"),
        ("TAA", "*"),
        ("TAG", "*"),
        ("TGA", "*"),
    ],
)
def test_translate_codon_normal_and_stop(codon, expected):
    assert translate_codon(codon) == expected


@pytest.mark.parametrize("bad_codon", ["", "AT", "ATGC", "ATN", "atg"])
def test_translate_codon_invalid_raises(bad_codon):
    with pytest.raises(ValueError):
        translate_codon(bad_codon)


def test_translate_dna_frames_and_stop_behavior():
    assert translate_dna("ATGAAATAA") == "MK*"
    assert translate_dna("ATGAAATAA", stop_at_stop=True) == "MK"
    assert translate_dna("ATGAAATAGTGG", stop_at_stop=False) == "MK*W"
    assert translate_dna("ATGAAATAGTGG", stop_at_stop=True) == "MK"
    # Dư 1-2 nt ở cuối vẫn bỏ qua phần dư, không lỗi
    assert translate_dna("ATGAAACC") == "MK"
    # Frame 1 và 2
    assert translate_dna("AATGAAATAA", frame=1, stop_at_stop=True) == "MK"
    assert translate_dna("CCATGAAATAA", frame=2, stop_at_stop=True) == "MK"


@pytest.mark.parametrize(
    "seq,frame",
    [
        ("", 0),
        ("ATGNNN", 0),
        ("ATGAAA", 3),
        ("ATGAAA", -1),
    ],
)
def test_translate_dna_invalid_raises(seq, frame):
    with pytest.raises(ValueError):
        translate_dna(seq, frame=frame)


def test_reverse_complement_and_orf_helpers():
    assert reverse_complement("ATGAAA") == "TTTCAT"

    orf = find_orfs_one_frame("ATGAAAATGAAATAA")[0]
    assert (orf["start"], orf["end"], orf["protein"]) == (0, 15, "MKMK")

    assert find_orfs_one_frame("ATGAAAAAA") == []
    assert find_orfs_one_frame("ATGATAAGGG") == []

    with pytest.raises(ValueError):
        find_orfs_one_frame("ATGAAATAA", frame=3)
    with pytest.raises(ValueError):
        select_longest_orf([])


def test_tem1_gb_full_orf_matches_annotation():
    gb_path = Path(__file__).resolve().parent.parent / "data" / "raw" / "gb" / "TEM-1.gb"
    if not gb_path.exists():
        pytest.skip("TEM-1.gb not found")

    gb_record = SeqIO.read(gb_path, "genbank")
    orfs = find_orfs(str(gb_record.seq).upper())
    best_orf = select_longest_orf(orfs)
    checks = check_annotation(best_orf, gb_record)

    assert checks["matches_cds"] is True
    assert checks["matches_protein"] is True


def test_all_valid_gb_cds_translations_match_translate_dna():
    gb_dir = Path(__file__).resolve().parent.parent / "data" / "raw" / "gb"
    gb_paths = sorted(gb_dir.glob("*.gb"))
    if not gb_paths:
        pytest.skip("No GenBank files found in data/raw/gb")

    checked = 0
    for gb_path in gb_paths:
        gb_record = SeqIO.read(gb_path, "genbank")
        cds_list = [
            f for f in gb_record.features
            if f.type == "CDS" and "blaTEM" in f.qualifiers.get("gene", [])
        ]
        if len(cds_list) != 1:
            continue
        cds = cds_list[0]
        translations = cds.qualifiers.get("translation", [])
        if len(translations) != 1:
            continue

        cds_seq = str(cds.extract(gb_record.seq)).upper()
        if any(base not in "ATGC" for base in cds_seq):
            continue

        expected_protein = "".join(translations[0].split()).removesuffix("*")
        translated = translate_dna(cds_seq, stop_at_stop=True)
        assert translated == expected_protein, f"Mismatch in {gb_path.name}"
        checked += 1

    assert checked > 0
