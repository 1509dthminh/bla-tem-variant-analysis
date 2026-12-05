import csv
import re
from pathlib import Path
from fasta_io import read_fasta, normalize, validate
from global_alignment import global_align
from call_mutations import call_mutations
from run_classify import classify_real_data, write_mutations_protein_csv


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def generate_mutations_dna_csv(project_dir: Path | None = None) -> Path:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    clean_dir = project_dir / "data" / "clean"
    results_dir = project_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1. Đọc chuỗi tham chiếu gốc TEM-1
    ref_path = clean_dir / "TEM-1.fasta"
    if not ref_path.exists():
        raise FileNotFoundError(f"Không tìm thấy file gene gốc: {ref_path}")
    _, ref_seq = read_fasta(ref_path)
    ref_seq = normalize(ref_seq)
    validate(ref_seq)

    # 2. Tìm tất cả các biến thể còn lại (TEM-2, TEM-3, TEM-4,..., TEM-230+)
    variant_files = [
        p for p in sorted(clean_dir.glob("TEM-*.fasta"), key=lambda p: _variant_sort_key(p.stem))
        if p.stem != "TEM-1"
    ]
    all_mutations = []
    total = len(variant_files)

    for idx, var_path in enumerate(variant_files, start=1):
        var_name = var_path.stem

        _, var_seq = read_fasta(var_path)
        var_seq = normalize(var_seq)
        try:
            validate(var_seq)
        except ValueError as exc:
            print(f"[{idx}/{total}] Bỏ qua {var_name}: {exc}")
            continue

        # 3. Gióng hàng toàn cục giữa TEM-1 và biến thể
        _, aln_ref, aln_var = global_align(ref_seq, var_seq)

        # 4. Gọi đột biến
        muts = call_mutations(aln_ref, aln_var, var_name)
        all_mutations.extend(muts)
        print(f"[{idx}/{total}] {var_name}: {len(muts)} đột biến DNA")

    # 5. Ghi kết quả ra results/mutations_dna.csv
    output_path = results_dir / "mutations_dna.csv"
    fieldnames = ["variant", "position", "ref", "alt", "type", "length"]

    with output_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_mutations)

    print(f"Đã lưu kết quả đột biến DNA vào: {output_path}")
    return output_path


def generate_reference_mutations_csv(project_dir: Path | None = None) -> Path:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    results_dir = project_dir / "results"
    input_path = results_dir / "mutations_protein.csv"
    if not input_path.exists():
        raise FileNotFoundError(f"Không tìm thấy file: {input_path}")

    with input_path.open("r", encoding="utf-8", newline="") as f:
        rows = [
            {
                "variant": r["variant"],
                "aa_position": r["aa_position"],
                "aa_old": r["aa_old"],
                "aa_new": r["aa_new"],
            }
            for r in csv.DictReader(f)
            if r["aa_old"] and r["aa_new"] and r["aa_old"] != r["aa_new"]
        ]

    output_path = results_dir / "reference_mutations.csv"
    fieldnames = ["variant", "aa_position", "aa_old", "aa_new"]
    with output_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Đã lưu {len(rows)} đột biến tham chiếu aa vào: {output_path}")
    return output_path


def main(project_dir: Path | None = None) -> None:
    generate_mutations_dna_csv(project_dir)
    classified_rows = classify_real_data(project_dir)
    out_protein = write_mutations_protein_csv(classified_rows, project_dir)
    print(f"Đã lưu {len(classified_rows)} đột biến protein vào: {out_protein}")
    generate_reference_mutations_csv(project_dir)


if __name__ == "__main__":
    main()