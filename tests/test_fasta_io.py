import csv
import pytest

from fasta_io import main as fasta_io_main


def test_fasta_io_reads_cds_dir_and_extracts_tem_name_from_header(tmp_path):
    cds_dir = tmp_path / "data" / "raw" / "cds"
    cds_dir.mkdir(parents=True)

    (cds_dir / "TEM-1_cds.fasta").write_text(
        ">lcl|NG_050145.1_cds_1 [protein=broad-spectrum class A beta-lactamase TEM-1]\n"
        "ATGAGT\n",
        encoding="utf-8",
    )
    (cds_dir / "NG_050146.1_blaTEM.fasta").write_text(
        ">lcl|NG_050146.1_cds_1 [protein=extended-spectrum class A beta-lactamase TEM-10]\n"
        "ATGaat\n",
        encoding="utf-8",
    )
    (cds_dir / "NG_050175.1_blaTEM.fasta").write_text(
        ">lcl|NG_050175.1_cds_1 [protein=broad-spectrum class A beta-lactamase TEM-116]\n"
        "ATGRAA\n",
        encoding="utf-8",
    )

    fasta_io_main(project_dir=tmp_path)

    clean_dir = tmp_path / "data" / "clean"
    assert (clean_dir / "TEM-1.fasta").exists()
    assert (clean_dir / "TEM-10.fasta").read_text(encoding="utf-8") == ">TEM-10\nATGAAT\n"
    assert not (clean_dir / "TEM-116.fasta").exists()

    with (tmp_path / "results" / "seq_stats.csv").open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert {r["name"] for r in rows} == {"TEM-1", "TEM-10", "TEM-116"}


def test_fasta_io_raises_without_fallback_when_header_missing_tem_name(tmp_path):
    cds_dir = tmp_path / "data" / "raw" / "cds"
    cds_dir.mkdir(parents=True)

    (cds_dir / "TEM-1_cds.fasta").write_text(
        ">lcl|NG_050145.1_cds_1 [protein=unknown beta-lactamase]\nATGAGT\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="TEM-"):
        fasta_io_main(project_dir=tmp_path)
