from pathlib import Path
import pytest

from fetch_homologs import (
    build_family_proteins,
    load_or_fetch_homolog,
    parse_homolog_list,
)
from identity_matrix import read_proteins_fasta


def test_parse_homolog_list_handles_comments_tabs_and_spaces(tmp_path):
    list_file = tmp_path / "accession_homologs.txt"
    list_file.write_text(
        "# accession    name    class    note\n"
        "\n"
        "ACM04454.1\t  SHV-1\t   A\t    GenBank, 286 aa\n"
        "AGD80396.1    OXA-48   D        GenBank, 265 aa\n",
        encoding="utf-8",
    )

    entries = parse_homolog_list(list_file)
    assert len(entries) == 2
    assert entries[0]["accession"] == "ACM04454.1"
    assert entries[0]["name"] == "SHV-1"
    assert entries[1]["accession"] == "AGD80396.1"
    assert entries[1]["name"] == "OXA-48"

    with pytest.raises(FileNotFoundError):
        parse_homolog_list(tmp_path / "missing.txt")


def test_load_or_fetch_homolog_cached_and_downloaded(tmp_path):
    homologs_dir = tmp_path / "data" / "raw" / "homologs"
    homologs_dir.mkdir(parents=True)

    (homologs_dir / "ACM04454.1.fasta").write_text(
        ">ACM04454.1 SHV-1 [Klebsiella pneumoniae]\nMRYIR\n",
        encoding="utf-8",
    )

    def fail_if_called(_acc: str):
        raise AssertionError("Không được gọi mạng khi đã có file cache")

    header, seq, status = load_or_fetch_homolog(
        "ACM04454.1", homologs_dir, fetcher=fail_if_called
    )
    assert status == "cached"
    assert seq == "MRYIR"
    assert header.startswith("ACM04454.1")

    def fake_fetcher(acc: str):
        return f"{acc} OXA-48 [E. coli]", "MRVLAL"

    header2, seq2, status2 = load_or_fetch_homolog(
        "AGD80396.1", homologs_dir, fetcher=fake_fetcher
    )
    assert status2 == "downloaded"
    assert seq2 == "MRVLAL"
    assert header2 == "AGD80396.1 OXA-48 [E. coli]"
    assert (homologs_dir / "AGD80396.1.fasta").exists()


def test_build_family_proteins_writes_tem1_first_and_prints_status(tmp_path, capsys):
    raw_dir = tmp_path / "data" / "raw"
    homologs_dir = raw_dir / "homologs"
    results_dir = tmp_path / "results"
    homologs_dir.mkdir(parents=True)
    results_dir.mkdir(parents=True)

    (results_dir / "proteins.fasta").write_text(
        ">TEM-1\nMSIQH\n>TEM-2\nMSIKH\n", encoding="utf-8"
    )
    (raw_dir / "accession_homologs.txt").write_text(
        "# accession name\n"
        "ACM04454.1\tSHV-1\n"
        "AGD80396.1\tOXA-48\n"
        "BAD_ACC\tBadProt\n",
        encoding="utf-8",
    )
    (homologs_dir / "ACM04454.1.fasta").write_text(
        ">ACM04454.1 SHV-1 [K. pneumoniae]\nMRYIRL\n", encoding="utf-8"
    )

    def fake_fetcher(acc: str):
        if acc == "BAD_ACC":
            raise RuntimeError("not found")
        return f"{acc} OXA-48", "MRVL"

    rows = build_family_proteins(
        project_dir=tmp_path, fetcher=fake_fetcher, delay_seconds=0
    )

    assert len(rows) == 3
    assert rows[0] == {"accession": "ACM04454.1", "name": "SHV-1", "length": 6, "status": "cached"}
    assert rows[1] == {"accession": "AGD80396.1", "name": "OXA-48", "length": 4, "status": "downloaded"}
    assert rows[2]["accession"] == "BAD_ACC"
    assert rows[2]["length"] == 0
    assert rows[2]["status"].startswith("error:")

    out_lines = capsys.readouterr().out.strip().splitlines()
    assert len(out_lines) == 3
    assert "ACM04454.1\tSHV-1\t6\tcached" in out_lines[0]
    assert "AGD80396.1\tOXA-48\t4\tdownloaded" in out_lines[1]

    family_fasta = results_dir / "family_proteins.fasta"
    parsed = read_proteins_fasta(family_fasta)
    assert list(parsed.keys()) == ["TEM-1", "SHV-1", "OXA-48"]
    assert parsed["TEM-1"] == "MSIQH"
    assert parsed["SHV-1"] == "MRYIRL"
    assert parsed["OXA-48"] == "MRVL"
