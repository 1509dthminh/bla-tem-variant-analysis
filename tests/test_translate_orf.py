import csv
from pathlib import Path
import pytest

from translate_orf import main as translate_orf_main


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
