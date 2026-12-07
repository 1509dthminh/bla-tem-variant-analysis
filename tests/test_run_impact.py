import csv
import shutil
from pathlib import Path

import pytest

from run_impact import COMPARE_FIELDNAMES, IMPACT_FIELDNAMES, run_impact

ROOT = Path(__file__).resolve().parent.parent
BLOSUM_SRC = ROOT / "data" / "blosum62.txt"


def _setup_mini_project(tmp_path: Path, with_reference: bool = True) -> Path:
    (tmp_path / "data").mkdir(parents=True)
    (tmp_path / "results").mkdir(parents=True)
    shutil.copy(BLOSUM_SRC, tmp_path / "data" / "blosum62.txt")

    (tmp_path / "results" / "mutations_protein.csv").write_text(
        "variant,aa_position,codon_old,codon_new,aa_old,aa_new,type,dna_position,length\n"
        "TEM-10,162,CGT,AGT,R,S,missense,484,1\n"
        "TEM-2,6,TTT,TTC,F,F,synonymous,18,1\n"
        "TEM-2,37,CAG,AAG,Q,K,missense,109,1\n"
        "TEM-123,245,,,,,inframe_deletion,733,3\n",
        encoding="utf-8",
    )

    if with_reference:
        (tmp_path / "results" / "reference_mutations.csv").write_text(
            "variant,aa_position,aa_old,aa_new\n"
            "TEM-2,37,Q,K\n",
            encoding="utf-8",
        )

    # TEM-1: 4 aa (M E R Q) -> TEM-2: M E R K (1 mismatch), TEM-10: M E R S (1 mismatch),
    # TEM-123: M E R (1 gap, 0 mismatches vs n_missense=0 -> check=True)
    (tmp_path / "results" / "proteins.fasta").write_text(
        ">TEM-1 reference\n"
        "MERQ\n"
        ">TEM-10 extended-spectrum\n"
        "MERS\n"
        ">TEM-2 broad-spectrum\n"
        "MERK\n"
        ">TEM-123 deletion\n"
        "MER\n",
        encoding="utf-8",
    )
    return tmp_path


def test_run_impact_creates_both_csvs_with_expected_columns_and_values(tmp_path):
    project_dir = _setup_mini_project(tmp_path, with_reference=True)

    impact_path, compare_path = run_impact(project_dir=project_dir)

    assert impact_path == project_dir / "results" / "protein_impact.csv"
    assert compare_path == project_dir / "results" / "protein_compare.csv"
    assert impact_path.exists()
    assert compare_path.exists()

    with impact_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == IMPACT_FIELDNAMES
        impact_rows = list(reader)

    assert len(impact_rows) == 4

    # TEM-10 R164S (pos 162 -> Ambler 164), không nằm trong reference_mutations.csv
    r0 = impact_rows[0]
    assert r0["variant"] == "TEM-10"
    assert r0["aa_position"] == "162"
    assert r0["ambler_position"] == "164"
    assert r0["label"] == "R164S"
    assert r0["blosum62"] == "-1"
    assert r0["class_change"] == "basic->hydroxyl"
    assert r0["known_site"] == ""

    # TEM-2 synonymous (pos 6 -> Ambler 8, các cột missense rỗng)
    r1 = impact_rows[1]
    assert r1["type"] == "synonymous"
    assert r1["ambler_position"] == "8"
    assert r1["label"] == ""
    assert r1["blosum62"] == ""
    assert r1["class_change"] == ""
    assert r1["known_site"] == ""

    # TEM-2 Q39K (pos 37 -> Ambler 39), khớp reference_mutations.csv
    r2 = impact_rows[2]
    assert r2["label"] == "Q39K"
    assert r2["ambler_position"] == "39"
    assert r2["blosum62"] == "1"
    assert r2["class_change"] == "amide->basic"
    assert r2["known_site"] == "Q39K"

    # TEM-123 inframe_deletion (pos 245 -> Ambler 248)
    r3 = impact_rows[3]
    assert r3["type"] == "inframe_deletion"
    assert r3["ambler_position"] == "248"
    assert r3["label"] == ""

    with compare_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == COMPARE_FIELDNAMES
        compare_rows = list(reader)

    # Sắp xếp theo số: TEM-2, TEM-10, TEM-123
    assert [r["variant"] for r in compare_rows] == ["TEM-2", "TEM-10", "TEM-123"]
    assert all(r["ref"] == "TEM-1" for r in compare_rows)

    tem2 = compare_rows[0]
    assert tem2["matches"] == "3"
    assert tem2["mismatches"] == "1"
    assert tem2["gaps"] == "0"
    assert tem2["n_missense"] == "1"
    assert tem2["check"] == "True"
    assert float(tem2["identity"]) == pytest.approx(0.75)

    tem123 = compare_rows[2]
    assert tem123["gaps"] == "1"
    assert tem123["mismatches"] == "0"
    assert tem123["n_missense"] == "0"
    assert tem123["check"] == "True"


def test_run_impact_without_reference_leaves_known_site_empty(tmp_path):
    project_dir = _setup_mini_project(tmp_path, with_reference=False)
    impact_path, _ = run_impact(project_dir=project_dir)

    with impact_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    assert all(r["known_site"] == "" for r in rows)


def test_run_impact_sets_check_false_when_mismatches_differ_from_n_missense(tmp_path):
    project_dir = _setup_mini_project(tmp_path, with_reference=False)
    # Gán protein TEM-2 khác 2 aa nhưng mutations_protein chỉ có 1 missense
    (project_dir / "results" / "proteins.fasta").write_text(
        ">TEM-1\nMERQ\n>TEM-2\nMEKK\n>TEM-10\nMERS\n",
        encoding="utf-8",
    )

    _, compare_path = run_impact(project_dir=project_dir)
    with compare_path.open("r", encoding="utf-8", newline="") as f:
        rows = {r["variant"]: r for r in csv.DictReader(f)}

    assert rows["TEM-2"]["mismatches"] == "2"
    assert rows["TEM-2"]["n_missense"] == "1"
    assert rows["TEM-2"]["check"] == "False"
    assert rows["TEM-10"]["check"] == "True"


def test_run_impact_raises_when_reference_protein_missing(tmp_path):
    project_dir = _setup_mini_project(tmp_path, with_reference=False)
    (project_dir / "results" / "proteins.fasta").write_text(
        ">TEM-2\nMERK\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="TEM-1"):
        run_impact(project_dir=project_dir)
