import csv
import re
from pathlib import Path
from typing import NamedTuple

VALIDATION_FIELDNAMES = [
    "variant",
    "aa_position",
    "aa_old",
    "aa_new",
    "type",
    "in_pipeline",
    "in_reference",
    "status",
]


class Mutation(NamedTuple):
    variant: str
    aa_position: int
    aa_old: str
    aa_new: str


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def _parse_mutation(row: dict) -> Mutation:
    pos_raw = (row.get("aa_position") or "").strip()
    if not pos_raw:
        raise ValueError(f"Thiếu aa_position ở dòng: {row}")
    return Mutation(
        variant=row["variant"].strip(),
        aa_position=int(pos_raw),
        aa_old=row.get("aa_old", "").strip().upper(),
        aa_new=row.get("aa_new", "").strip().upper(),
    )


def load_pipeline_mutations(path: Path) -> dict[Mutation, str]:
    """Đọc các thay đổi không đồng nghĩa từ results/protein_impact.csv kèm loại đột biến."""
    if not path.exists():
        raise FileNotFoundError(f"Không tìm thấy file pipeline: {path}")

    mutations: dict[Mutation, str] = {}
    with path.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            mut_type = row.get("type", "").strip()
            if mut_type == "synonymous":
                continue
            mutations[_parse_mutation(row)] = mut_type
    return mutations


def load_external_reference(path: Path) -> set[Mutation]:
    """Đọc tập đột biến tham chiếu từ results/reference_mutations.csv."""
    if not path.exists():
        raise FileNotFoundError(f"Không tìm thấy file tham chiếu: {path}")

    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if "aa_position" not in (reader.fieldnames or []):
            raise ValueError(f"{path}: thiếu cột aa_position")
        return {_parse_mutation(row) for row in reader}


def build_validation_rows(
    pipeline_muts: dict[Mutation, str],
    reference_muts: set[Mutation],
) -> list[dict]:
    """Đối chiếu kết quả pipeline với tham chiếu và tạo các dòng cho validation.csv."""
    all_muts = sorted(
        set(pipeline_muts) | reference_muts,
        key=lambda m: (_variant_sort_key(m.variant), m.aa_position, m.aa_old, m.aa_new),
    )

    rows: list[dict] = []
    for mut in all_muts:
        in_pipeline = mut in pipeline_muts
        in_reference = mut in reference_muts
        if in_pipeline and in_reference:
            status = "match"
        elif in_pipeline:
            status = "pipeline_only"
        else:
            status = "reference_only"

        rows.append(
            {
                "variant": mut.variant,
                "aa_position": mut.aa_position,
                "aa_old": mut.aa_old,
                "aa_new": mut.aa_new,
                "type": pipeline_muts.get(mut, ""),
                "in_pipeline": in_pipeline,
                "in_reference": in_reference,
                "status": status,
            }
        )
    return rows


def summarize_validation(rows: list[dict]) -> dict[str, int]:
    """Đếm số dòng match, pipeline_only và reference_only."""
    counts = {"total": len(rows), "match": 0, "pipeline_only": 0, "reference_only": 0}
    for row in rows:
        counts[row["status"]] += 1
    return counts


def compare_reference(project_dir: Path | None = None) -> Path:
    """So sánh results/protein_impact.csv với results/reference_mutations.csv và ghi results/validation.csv."""
    root = Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)
    results_dir = root / "results"

    pipeline_muts = load_pipeline_mutations(results_dir / "protein_impact.csv")
    reference_muts = load_external_reference(results_dir / "reference_mutations.csv")
    rows = build_validation_rows(pipeline_muts, reference_muts)

    out_path = results_dir / "validation.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=VALIDATION_FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    return out_path


if __name__ == "__main__":
    output_path = compare_reference()
    with output_path.open("r", encoding="utf-8", newline="") as f:
        summary = summarize_validation(list(csv.DictReader(f)))
    print(
        f"Đã lưu {summary['total']} dòng vào {output_path} "
        f"(match={summary['match']}, pipeline_only={summary['pipeline_only']}, "
        f"reference_only={summary['reference_only']})"
    )
