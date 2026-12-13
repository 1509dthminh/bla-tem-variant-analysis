import csv
from pathlib import Path

import pytest

from compare_reference import (
    VALIDATION_FIELDNAMES,
    Mutation,
    compare_reference,
    load_external_reference,
    load_pipeline_mutations,
    summarize_validation,
)


def _write_csv(path: Path, header: str, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(header + body, encoding="utf-8")


def _read_csv(path: Path) -> tuple[list[str] | None, list[dict]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        return reader.fieldnames, list(reader)


def test_compare_reference_detects_match_pipeline_only_and_reference_only(tmp_path):
    results_dir = tmp_path / "results"
    _write_csv(
        results_dir / "protein_impact.csv",
        "variant,aa_position,ambler_position,label,aa_old,aa_new,type,blosum62,class_change,known_site\n",
        "TEM-10,162,164,R164S,R,S,missense,-1,basic->hydroxyl,R164S\n"
        "TEM-2,6,8,,F,F,synonymous,,,\n"
        "TEM-2,37,39,Q39K,Q,K,missense,1,amide->basic,Q39K\n"
        "TEM-123,245,248,,,,inframe_deletion,,,\n",
    )
    _write_csv(
        results_dir / "reference_mutations.csv",
        "variant,aa_position,aa_old,aa_new\n",
        "TEM-2,37,Q,K\n"
        "TEM-123,245,A,-\n"
        "TEM-131,19,L,F\n"
        "TEM-239,5,H,QY\n",
    )

    out_path = compare_reference(project_dir=tmp_path)
    assert out_path == results_dir / "validation.csv"

    fieldnames, rows = _read_csv(out_path)
    assert fieldnames == VALIDATION_FIELDNAMES
    assert [(r["variant"], r["aa_position"], r["aa_old"], r["aa_new"], r["type"], r["status"]) for r in rows] == [
        ("TEM-2", "37", "Q", "K", "missense", "match"),
        ("TEM-10", "162", "R", "S", "missense", "pipeline_only"),
        ("TEM-123", "245", "", "", "inframe_deletion", "pipeline_only"),
        ("TEM-123", "245", "A", "-", "", "reference_only"),
        ("TEM-131", "19", "L", "F", "", "reference_only"),
        ("TEM-239", "5", "H", "QY", "", "reference_only"),
    ]
    assert summarize_validation(rows) == {
        "total": 6,
        "match": 1,
        "pipeline_only": 2,
        "reference_only": 3,
    }


def test_load_pipeline_mutations_keeps_non_synonymous_and_skips_synonymous(tmp_path):
    impact_path = tmp_path / "protein_impact.csv"
    _write_csv(
        impact_path,
        "variant,aa_position,ambler_position,label,aa_old,aa_new,type,blosum62,class_change,known_site\n",
        "TEM-2,6,8,,F,F,synonymous,,,\n"
        "TEM-2,37,39,Q39K,Q,K,missense,1,amide->basic,\n"
        "TEM-178,40,42,,,,frameshift,,,\n"
        "TEM-239,5,7,,,,inframe_insertion,,,\n",
    )

    loaded = load_pipeline_mutations(impact_path)
    assert loaded == {
        Mutation("TEM-2", 37, "Q", "K"): "missense",
        Mutation("TEM-178", 40, "", ""): "frameshift",
        Mutation("TEM-239", 5, "", ""): "inframe_insertion",
    }


def test_load_external_reference_normalizes_whitespace_and_case(tmp_path):
    ref_path = tmp_path / "reference_mutations.csv"
    _write_csv(
        ref_path,
        "variant,aa_position,aa_old,aa_new\n",
        " TEM-4 ,102, e , k \n"
        "TEM-178,40,arv,sts\n",
    )

    assert load_external_reference(ref_path) == {
        Mutation("TEM-4", 102, "E", "K"),
        Mutation("TEM-178", 40, "ARV", "STS"),
    }


def test_compare_reference_errors_on_missing_files_or_bad_columns(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_pipeline_mutations(tmp_path / "missing.csv")
    with pytest.raises(FileNotFoundError):
        load_external_reference(tmp_path / "missing_ref.csv")

    bad_ref = tmp_path / "bad_ref.csv"
    _write_csv(bad_ref, "variant,pos,aa_old,aa_new\n", "TEM-2,37,Q,K\n")
    with pytest.raises(ValueError, match="aa_position"):
        load_external_reference(bad_ref)


def test_generate_reference_mutations_csv_reads_gb_translations(tmp_path):
    from main import generate_reference_mutations_csv

    gb_dir = tmp_path / "data" / "raw" / "gb"
    gb_dir.mkdir(parents=True)
    (gb_dir / "TEM-1.gb").write_text('/translation="MSIQHF"\n', encoding="utf-8")
    (gb_dir / "NG_050234.1_TEM-2.gb").write_text('/translation="MSIKHF"\n', encoding="utf-8")
    (gb_dir / "NG_050239.1_TEM-239.gb").write_text('/translation="MSIQYYF"\n', encoding="utf-8")

    out_path = generate_reference_mutations_csv(project_dir=tmp_path)
    fieldnames, rows = _read_csv(out_path)
    assert fieldnames == ["variant", "aa_position", "aa_old", "aa_new"]
    assert rows == [
        {"variant": "TEM-2", "aa_position": "4", "aa_old": "Q", "aa_new": "K"},
        {"variant": "TEM-239", "aa_position": "5", "aa_old": "H", "aa_new": "YY"},
    ]
