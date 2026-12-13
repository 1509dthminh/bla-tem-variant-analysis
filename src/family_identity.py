import csv
from pathlib import Path

from fetch_homologs import parse_homolog_list
from identity_matrix import (
    build_alignment_identity_matrix,
    read_proteins_fasta,
    write_identity_matrix_csv,
)
from protein_align import load_blosum62

VS_TEM1_FIELDS = ["name", "class", "length_aa", "identity_vs_TEM-1"]


def run_family_identity(
    project_dir: str | Path | None = None,
    gap: int = -4,
) -> tuple[Path, Path]:
    root = Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)
    fasta_path = root / "results" / "family_proteins.fasta"
    homologs_path = root / "data" / "raw" / "accession_homologs.txt"
    blosum_path = root / "data" / "blosum62.txt"

    proteins = read_proteins_fasta(fasta_path)
    if "TEM-1" not in proteins:
        raise ValueError(f"Không tìm thấy TEM-1 trong {fasta_path}")

    names = list(proteins.keys())
    entries = parse_homolog_list(homologs_path)
    class_by_name = {"TEM-1": "A", **{e["name"]: e["ambler_class"] for e in entries}}
    blosum62 = load_blosum62(str(blosum_path))

    matrix = build_alignment_identity_matrix(names, proteins, blosum62, gap=gap)
    identity_csv = write_identity_matrix_csv(
        names, matrix, root / "results" / "family_identity.csv"
    )

    tem1_row = matrix[names.index("TEM-1")]
    vs_tem1_csv = root / "results" / "family_vs_tem1.csv"
    with vs_tem1_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=VS_TEM1_FIELDS)
        writer.writeheader()
        for name, ident in zip(names, tem1_row):
            writer.writerow(
                {
                    "name": name,
                    "class": class_by_name.get(name, ""),
                    "length_aa": len(proteins[name]),
                    "identity_vs_TEM-1": ident,
                }
            )

    return identity_csv, vs_tem1_csv


if __name__ == "__main__":
    id_path, vs_path = run_family_identity()
    print(f"Đã ghi ma trận họ protein: {id_path}")
    print(f"Đã ghi bảng so sánh với TEM-1: {vs_path}")
