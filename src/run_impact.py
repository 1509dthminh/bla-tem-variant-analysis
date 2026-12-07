import csv
import re
from collections import Counter
from pathlib import Path

from protein_align import load_blosum62
from protein_impact import annotate_row, compare_variant, load_reference, seq_to_ambler

IMPACT_FIELDNAMES = [
    "variant",
    "aa_position",
    "ambler_position",
    "label",
    "aa_old",
    "aa_new",
    "type",
    "blosum62",
    "class_change",
    "known_site",
]

COMPARE_FIELDNAMES = [
    "variant",
    "ref",
    "score",
    "length",
    "matches",
    "mismatches",
    "gaps",
    "identity",
    "similarity",
    "n_missense",
    "check",
]


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def _read_proteins_fasta(path: Path) -> dict[str, str]:
    """Đọc file FASTA protein thành dict {variant_name: sequence}."""
    proteins: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []

    with path.open("r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    proteins[current_name] = "".join(chunks)
                current_name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line)

    if current_name is not None:
        proteins[current_name] = "".join(chunks)

    return proteins


def build_impact_rows(
    mutations_path: Path,
    matrix: dict[str, dict[str, int]],
    reference: set | None = None,
) -> list[dict]:
    """Chú thích từng dòng đột biến protein theo BLOSUM62, nhóm hóa học và Ambler."""
    rows: list[dict] = []
    with mutations_path.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            annotated = annotate_row(row, matrix, reference)
            aa_pos = str(row.get("aa_position", "")).strip()
            ambler_pos = seq_to_ambler(int(aa_pos)) if aa_pos else ""
            rows.append(
                {
                    "variant": annotated["variant"],
                    "aa_position": aa_pos,
                    "ambler_position": ambler_pos,
                    "label": annotated["label"],
                    "aa_old": annotated["aa_old"],
                    "aa_new": annotated["aa_new"],
                    "type": annotated["type"],
                    "blosum62": annotated["blosum62"],
                    "class_change": annotated["class_change"],
                    "known_site": annotated["known_site"],
                }
            )
    return rows


def build_compare_rows(
    proteins: dict[str, str],
    matrix: dict[str, dict[str, int]],
    missense_counts: Counter[str],
    ref_name: str = "TEM-1",
) -> list[dict]:
    """Gióng hàng từng protein biến thể với chuỗi tham chiếu và kiểm tra chéo số missense."""
    if ref_name not in proteins:
        raise ValueError(f"Không tìm thấy chuỗi tham chiếu {ref_name} trong proteins.fasta")

    ref_prot = proteins[ref_name]
    sorted_variants = sorted(
        (name for name in proteins if name != ref_name),
        key=_variant_sort_key,
    )

    rows: list[dict] = []
    for variant_name in sorted_variants:
        stats = compare_variant(ref_prot, proteins[variant_name], matrix)
        n_missense = missense_counts[variant_name]
        rows.append(
            {
                "variant": variant_name,
                "ref": ref_name,
                "score": stats["score"],
                "length": stats["length"],
                "matches": stats["matches"],
                "mismatches": stats["mismatches"],
                "gaps": stats["gaps"],
                "identity": round(stats["identity"], 6),
                "similarity": round(stats["similarity"], 6),
                "n_missense": n_missense,
                "check": stats["mismatches"] == n_missense,
            }
        )
    return rows


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def run_impact(project_dir: Path | None = None) -> tuple[Path, Path]:
    """Chạy phân tích tác động protein và xuất protein_impact.csv cùng protein_compare.csv."""
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    blosum_path = project_dir / "data" / "blosum62.txt"
    results_dir = project_dir / "results"
    mutations_path = results_dir / "mutations_protein.csv"
    proteins_path = results_dir / "proteins.fasta"
    ref_muts_path = results_dir / "reference_mutations.csv"

    matrix = load_blosum62(str(blosum_path))
    reference = load_reference(str(ref_muts_path)) if ref_muts_path.exists() else None

    impact_rows = build_impact_rows(mutations_path, matrix, reference)
    missense_counts = Counter(
        r["variant"] for r in impact_rows if r["type"] == "missense"
    )

    proteins = _read_proteins_fasta(proteins_path)
    compare_rows = build_compare_rows(proteins, matrix, missense_counts)

    impact_out = _write_csv(
        results_dir / "protein_impact.csv", IMPACT_FIELDNAMES, impact_rows
    )
    compare_out = _write_csv(
        results_dir / "protein_compare.csv", COMPARE_FIELDNAMES, compare_rows
    )
    return impact_out, compare_out


if __name__ == "__main__":
    impact_path, compare_path = run_impact()
    print(f"Đã lưu protein_impact.csv vào: {impact_path}")
    print(f"Đã lưu protein_compare.csv vào: {compare_path}")
