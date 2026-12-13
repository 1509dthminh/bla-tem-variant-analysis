import csv
import re
from difflib import SequenceMatcher
from pathlib import Path
from fasta_io import read_fasta, normalize, validate
from global_alignment import global_align
from call_mutations import call_mutations


def _resolve_project_dir(project_dir: Path | None) -> Path:
    return Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def _extract_gb_tem_name(gb_path: Path) -> str:
    match = re.search(r"(?:^|_)(TEM-[A-Za-z0-9-]+)$", gb_path.stem)
    if not match:
        raise ValueError(f"{gb_path}: không tìm thấy tên biến thể TEM- trong tên file")
    return match.group(1)


def _read_gb_translation(gb_path: Path) -> str:
    """Đọc chuỗi amino acid ở trường /translation của file GenBank."""
    text = gb_path.read_text(encoding="utf-8")
    match = re.search(r'/translation="([A-Za-z\s*]+)"', text)
    if not match:
        raise ValueError(f"{gb_path}: không tìm thấy trường /translation")
    return re.sub(r"\s+", "", match.group(1)).upper().removesuffix("*")


def _diff_protein_segments(ref_prot: str, var_prot: str) -> list[tuple[int, str, str]]:
    """So sánh chuỗi aa biến thể với gene gốc, trả về (vị trí 1-based, đoạn gốc, đoạn biến thể)."""
    if len(ref_prot) == len(var_prot):
        return [
            (i + 1, ref_aa, var_aa)
            for i, (ref_aa, var_aa) in enumerate(zip(ref_prot, var_prot))
            if ref_aa != var_aa
        ]

    diffs: list[tuple[int, str, str]] = []
    for tag, i1, i2, j1, j2 in SequenceMatcher(None, ref_prot, var_prot, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        pos = (i1 if i1 > 0 else 1) if tag == "insert" else i1 + 1
        old_seg = ref_prot[i1:i2] or "-"
        new_seg = var_prot[j1:j2] or "-"
        diffs.append((pos, old_seg, new_seg))
    return diffs


def generate_mutations_dna_csv(project_dir: Path | None = None) -> Path:
    project_dir = _resolve_project_dir(project_dir)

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
    """So sánh /translation trong các file .gb với TEM-1.gb để xuất results/reference_mutations.csv."""
    project_dir = _resolve_project_dir(project_dir)

    gb_dir = project_dir / "data" / "raw" / "gb"
    gb_paths = sorted(gb_dir.glob("*.gb"))
    if not gb_paths:
        raise FileNotFoundError(f"Không tìm thấy file GenBank trong: {gb_dir}")

    translations = {_extract_gb_tem_name(p): _read_gb_translation(p) for p in gb_paths}
    if "TEM-1" not in translations:
        raise FileNotFoundError(f"Không tìm thấy bản ghi tham chiếu TEM-1 trong: {gb_dir}")

    ref_prot = translations["TEM-1"]
    rows: list[dict] = []
    for variant_name in sorted((n for n in translations if n != "TEM-1"), key=_variant_sort_key):
        for pos, aa_old, aa_new in _diff_protein_segments(ref_prot, translations[variant_name]):
            rows.append(
                {
                    "variant": variant_name,
                    "aa_position": pos,
                    "aa_old": aa_old,
                    "aa_new": aa_new,
                }
            )

    results_dir = project_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    output_path = results_dir / "reference_mutations.csv"
    fieldnames = ["variant", "aa_position", "aa_old", "aa_new"]
    with output_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Đã lưu {len(rows)} đột biến tham chiếu aa từ GenBank vào: {output_path}")
    return output_path


def main(project_dir: Path | None = None) -> None:
    from run_classify import classify_real_data, write_mutations_protein_csv

    generate_mutations_dna_csv(project_dir)
    classified_rows = classify_real_data(project_dir)
    out_protein = write_mutations_protein_csv(classified_rows, project_dir)
    print(f"Đã lưu {len(classified_rows)} đột biến protein vào: {out_protein}")
    generate_reference_mutations_csv(project_dir)


if __name__ == "__main__":
    main()
