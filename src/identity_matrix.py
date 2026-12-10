import csv
import re
from pathlib import Path

from protein_align import check_protein, global_align, load_blosum62, protein_stats

# Mẫu 30 biến thể đại diện (sắp theo thứ tự số tự nhiên):
# - 10 biến thể chuẩn/cổ điển (TEM-1..TEM-10)
# - 13 biến thể ESBL / IRT tiêu biểu (TEM-12..TEM-166)
# - 4 biến thể nhiều đột biến điểm / trường hợp biên (TEM-60, TEM-125, TEM-193, TEM-194)
# - 3 biến thể có chèn/xóa lệch độ dài (TEM-123: 285 aa, TEM-178: 285 aa, TEM-239: 287 aa)
SAMPLE_30_VARIANTS = [
    "TEM-1",
    "TEM-2",
    "TEM-3",
    "TEM-4",
    "TEM-5",
    "TEM-6",
    "TEM-7",
    "TEM-8",
    "TEM-9",
    "TEM-10",
    "TEM-12",
    "TEM-15",
    "TEM-19",
    "TEM-20",
    "TEM-21",
    "TEM-24",
    "TEM-26",
    "TEM-28",
    "TEM-30",
    "TEM-52",
    "TEM-60",
    "TEM-88",
    "TEM-116",
    "TEM-123",
    "TEM-125",
    "TEM-166",
    "TEM-178",
    "TEM-193",
    "TEM-194",
    "TEM-239",
]


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def read_proteins_fasta(path: str | Path) -> dict[str, str]:
    """Đọc file multi-FASTA protein thành dict {variant_name: sequence}."""
    path = Path(path)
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


def hamming_distance(seq1: str, seq2: str) -> int:
    """Tính khoảng cách Hamming cho 2 chuỗi protein cùng độ dài, không chứa gap."""
    check_protein(seq1)
    check_protein(seq2)
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Hai chuỗi protein phải cùng độ dài để tính Hamming ({len(seq1)} != {len(seq2)})"
        )
    return sum(a != b for a, b in zip(seq1, seq2))


def hamming_identity(seq1: str, seq2: str) -> float:
    """Tính độ tương đồng (identity trong [0, 1]) bằng Hamming cho cặp protein cùng độ dài không gap."""
    dist = hamming_distance(seq1, seq2)
    return 1.0 - dist / len(seq1)


def build_hamming_identity_matrix(
    names: list[str],
    proteins: dict[str, str],
    digits: int = 6,
) -> list[list[float]]:
    """Tạo ma trận tương đồng vuông N×N bằng Hamming (yêu cầu mọi chuỗi cùng độ dài, không gap)."""
    n = len(names)
    matrix = [[0.0] * n for _ in range(n)]

    for i in range(n):
        seq_i = proteins[names[i]]
        check_protein(seq_i)
        matrix[i][i] = 1.0
        for j in range(i + 1, n):
            val = round(hamming_identity(seq_i, proteins[names[j]]), digits)
            matrix[i][j] = val
            matrix[j][i] = val

    return matrix


def build_alignment_identity_matrix(
    names: list[str],
    proteins: dict[str, str],
    blosum62: dict[str, dict[str, int]],
    gap: int = -4,
    digits: int = 6,
) -> list[list[float]]:
    """Tạo ma trận tương đồng đối xứng N×N bằng global_align (BLOSUM62)."""
    n = len(names)
    matrix = [[0.0] * n for _ in range(n)]

    for i in range(n):
        seq_i = proteins[names[i]]
        check_protein(seq_i)
        matrix[i][i] = 1.0
        for j in range(i + 1, n):
            seq_j = proteins[names[j]]
            _, aligned_i, aligned_j = global_align(seq_i, seq_j, blosum62, gap=gap)
            _, _, _, _, identity, _ = protein_stats(aligned_i, aligned_j, blosum62)
            val = round(identity, digits)
            matrix[i][j] = val
            matrix[j][i] = val

    return matrix


def compare_hamming_vs_alignment(
    names: list[str],
    proteins: dict[str, str],
    align_matrix: list[list[float]],
    digits: int = 6,
) -> dict:
    """Đối chiếu kết quả Hamming và global_align trên các cặp protein cùng độ dài."""
    total_same_len = 0
    exact_matches = 0
    diffs: list[dict] = []

    n = len(names)
    for i in range(n):
        for j in range(i + 1, n):
            seq_i = proteins[names[i]]
            seq_j = proteins[names[j]]
            if len(seq_i) != len(seq_j):
                continue
            total_same_len += 1
            h_id = round(hamming_identity(seq_i, seq_j), digits)
            a_id = align_matrix[i][j]
            if h_id == a_id:
                exact_matches += 1
            else:
                diffs.append(
                    {
                        "seq1": names[i],
                        "seq2": names[j],
                        "hamming_identity": h_id,
                        "align_identity": a_id,
                    }
                )

    return {
        "total_same_len_pairs": total_same_len,
        "exact_matches": exact_matches,
        "diffs": diffs,
    }


def write_identity_matrix_csv(
    names: list[str],
    matrix: list[list[float]],
    output_path: str | Path,
) -> Path:
    """Ghi ma trận vuông N×N ra file CSV với cột đầu là 'variant'."""
    if len(matrix) != len(names) or any(len(row) != len(names) for row in matrix):
        raise ValueError("Kích thước ma trận không khớp với danh sách tên biến thể")

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["variant", *names])
        for name, row in zip(names, matrix):
            writer.writerow([name, *row])

    return out


def main(
    project_dir: str | Path | None = None,
    sample_names: list[str] | None = None,
    gap: int = -4,
) -> Path:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    proteins_path = project_dir / "results" / "proteins.fasta"
    blosum_path = project_dir / "data" / "blosum62.txt"
    output_path = project_dir / "results" / "protein_identity.csv"

    proteins = read_proteins_fasta(proteins_path)
    blosum62 = load_blosum62(str(blosum_path))

    if sample_names is None:
        names = [name for name in SAMPLE_30_VARIANTS if name in proteins]
        if len(names) < len(SAMPLE_30_VARIANTS):
            missing = set(SAMPLE_30_VARIANTS) - set(names)
            raise ValueError(f"Thiếu biến thể trong proteins.fasta: {sorted(missing)}")
    else:
        names = sorted(sample_names, key=_variant_sort_key)

    align_matrix = build_alignment_identity_matrix(names, proteins, blosum62, gap=gap)
    comparison = compare_hamming_vs_alignment(names, proteins, align_matrix)
    write_identity_matrix_csv(names, align_matrix, output_path)

    n = len(names)
    total_pairs = n * (n - 1) // 2
    print(f"Đã tính ma trận tương đồng {n}×{n} ({total_pairs} cặp) -> {output_path}")
    print(
        f"Đối chiếu Hamming vs global_align trên cặp cùng độ dài: "
        f"{comparison['exact_matches']}/{comparison['total_same_len_pairs']} cặp khớp tuyệt đối"
    )
    if comparison["diffs"]:
        print(
            f"Số cặp cùng độ dài nhưng global_align mở gap: {len(comparison['diffs'])} cặp "
            f"(ví dụ: {comparison['diffs'][0]})"
        )

    return output_path


if __name__ == "__main__":
    main()
