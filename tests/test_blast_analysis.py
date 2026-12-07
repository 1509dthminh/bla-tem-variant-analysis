import csv
from pathlib import Path
import pytest

from blast_analysis import BLAST_HIT_FIELDS, parse_blast_hits, write_top_blast_hits


def test_parse_blast_hits_ncbi_hit_table_format(tmp_path):
    csv_file = tmp_path / "TEM_1_blastp.csv"
    csv_file.write_text(
        "# comment line\n"
        "\n"
        "TEM-1,AII99784.1,100.000,286,0,0,1,286,72,357,0.0,591,100.00\n"
        "TEM-1,APX42443.1,100.000,285,0,0,2,286,49,333,1e-180,590,100.00\n",
        encoding="utf-8",
    )

    hits = parse_blast_hits(
        csv_file,
        query_lengths={"TEM-1": 286},
        hit_titles={"AII99784.1": "bla_A7120", "APX42443.1": "beta-lactamase TEM-1"},
        fetch_titles=False,
    )

    assert len(hits) == 2
    assert list(hits[0].keys()) == BLAST_HIT_FIELDS
    assert hits[0] == {
        "query": "TEM-1",
        "accession": "AII99784.1",
        "hit_name": "bla_A7120",
        "identity_pct": 100.0,
        "alignment_length": 286,
        "evalue": 0.0,
        "bit_score": 591.0,
        "query_coverage_pct": 100.0,
    }
    assert hits[1]["accession"] == "APX42443.1"
    assert hits[1]["evalue"] == pytest.approx(1e-180)
    assert hits[1]["query_coverage_pct"] == 99.65


def test_parse_blast_hits_headered_csv_and_errors(tmp_path):
    headered = tmp_path / "headered.csv"
    headered.write_text(
        "query,accession,hit_name,identity_pct,alignment_length,evalue,bit_score,query_coverage_pct\n"
        "TEM-2,CAA48214.1,beta-lactamase,99.65,286,0.0,588.0,100.0\n",
        encoding="utf-8",
    )
    hits = parse_blast_hits(headered, fetch_titles=False)
    assert len(hits) == 1
    assert hits[0]["query"] == "TEM-2"
    assert hits[0]["hit_name"] == "beta-lactamase"
    assert hits[0]["identity_pct"] == 99.65

    bad_csv = tmp_path / "bad.csv"
    bad_csv.write_text("TEM-1,ACC1,100.0,286\n", encoding="utf-8")
    with pytest.raises(ValueError):
        parse_blast_hits(bad_csv, fetch_titles=False)

    with pytest.raises(FileNotFoundError):
        parse_blast_hits(tmp_path / "missing.csv", fetch_titles=False)


def test_write_top_blast_hits_keeps_first_10_per_query_sorted(tmp_path):
    raw_dir = tmp_path / "data" / "raw" / "blast_raw"
    results_dir = tmp_path / "results"
    raw_dir.mkdir(parents=True)
    results_dir.mkdir(parents=True)
    (results_dir / "proteins.fasta").write_text(
        ">TEM-1\n" + ("M" * 286) + "\n>TEM-10\n" + ("M" * 286) + "\n",
        encoding="utf-8",
    )

    for q_name, fname in [("TEM-10", "TEM_10_blastp.csv"), ("TEM-1", "TEM_1_blastp.csv")]:
        lines = [
            f"{q_name},ACC_{i}.1,99.0,286,1,0,1,286,1,286,0.0,{600 - i},99.5"
            for i in range(15)
        ]
        (raw_dir / fname).write_text("\n".join(lines) + "\n", encoding="utf-8")

    out_path = write_top_blast_hits(project_dir=tmp_path, top_n=10, fetch_titles=False)
    assert out_path == results_dir / "blastp_hits.csv"

    with out_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 20
    assert [r["query"] for r in rows[:10]] == ["TEM-1"] * 10
    assert [r["query"] for r in rows[10:]] == ["TEM-10"] * 10
    assert rows[0]["accession"] == "ACC_0.1"
    assert rows[9]["accession"] == "ACC_9.1"


def test_real_blast_raw_files_parse_cleanly():
    raw_dir = Path(__file__).resolve().parent.parent / "data" / "raw" / "blast_raw"
    csv_files = sorted(raw_dir.glob("*.csv"))
    if not csv_files:
        pytest.skip("No real BLAST CSV files found")

    hits = parse_blast_hits(csv_files[0], fetch_titles=False)
    assert len(hits) > 0
    assert list(hits[0].keys()) == BLAST_HIT_FIELDS
    assert 0.0 <= hits[0]["identity_pct"] <= 100.0
    assert 0.0 < hits[0]["query_coverage_pct"] <= 100.0
