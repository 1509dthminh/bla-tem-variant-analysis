import csv
import re
from pathlib import Path

from classify_mutations import (
    classify_variant,
    load_mutations_csv,
    verify_against_protein,
)
from fasta_io import normalize, read_fasta, validate

FIELDNAMES = [
    "variant",
    "aa_position",
    "codon_old",
    "codon_new",
    "aa_old",
    "aa_new",
    "type",
    "dna_position",
    "length",
]


def classify_real_data(project_dir: Path | None = None, strict: bool = False) -> list[dict]:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    ref_path = project_dir / "data" / "clean" / "TEM-1.fasta"
    dna_muts_path = project_dir / "results" / "mutations_dna.csv"
    proteins_path = project_dir / "results" / "proteins.fasta"

    _, ref_cds = read_fasta(ref_path)
    ref_cds = normalize(ref_cds)
    validate(ref_cds)

    mutations_by_variant = load_mutations_csv(dna_muts_path)

    proteins: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []
    with proteins_path.open("r", encoding="utf-8") as f:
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

    sorted_variants = sorted(
        mutations_by_variant,
        key=lambda name: (
            int(m.group(1)) if (m := re.search(r"(\d+)", name)) else 10**9,
            name,
        ),
    )

    all_rows: list[dict] = []
    for variant_name in sorted_variants:
        muts = mutations_by_variant[variant_name]
        if variant_name not in proteins:
            raise ValueError(f"Không tìm thấy protein của {variant_name} trong {proteins_path}")
        if not verify_against_protein(ref_cds, muts, proteins[variant_name]):
            msg = f"{variant_name}: protein sau khi áp đột biến không khớp {proteins_path}"
            if strict:
                raise ValueError(msg)
            print(f"Cảnh báo {msg}")
        all_rows.extend(classify_variant(ref_cds, muts, variant_name))

    return all_rows


def write_mutations_protein_csv(rows: list[dict], project_dir: Path | None = None) -> Path:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    results_dir = project_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    output_path = results_dir / "mutations_protein.csv"

    with output_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    return output_path


if __name__ == "__main__":
    classified_rows = classify_real_data()
    out_path = write_mutations_protein_csv(classified_rows)
    print(f"Đã lưu {len(classified_rows)} đột biến protein vào: {out_path}")
