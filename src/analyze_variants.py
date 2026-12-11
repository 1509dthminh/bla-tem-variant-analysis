from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: F401
import pandas as pd

from protein_impact import load_reference

SPECTRUM_COLUMNS = ["mut_type", "n_changes", "n_variants", "fraction"]


def load_inputs(
    project_dir: Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, set[tuple[int, str, str]]]:
    """Đọc các bảng kết quả đầu vào từ thư mục results/."""
    root = Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)
    results_dir = root / "results"

    mutations_df = pd.read_csv(results_dir / "mutations_protein.csv", keep_default_na=False)
    impact_df = pd.read_csv(results_dir / "protein_impact.csv", keep_default_na=False)

    ref_path = results_dir / "reference_mutations.csv"
    reference = load_reference(str(ref_path)) if ref_path.exists() else set()
    return mutations_df, impact_df, reference


def build_variant_spectrum(mutations_df: pd.DataFrame) -> pd.DataFrame:
    """Tổng hợp số lượng thay đổi, số biến thể và tỷ lệ theo từng loại đột biến."""
    if mutations_df.empty:
        return pd.DataFrame(columns=SPECTRUM_COLUMNS)

    grouped = (
        mutations_df.groupby("type", as_index=False)
        .agg(
            n_changes=("variant", "size"),
            n_variants=("variant", "nunique"),
        )
        .rename(columns={"type": "mut_type"})
    )
    total_changes = int(grouped["n_changes"].sum())
    grouped["fraction"] = (grouped["n_changes"] / total_changes).round(6)
    grouped = grouped.sort_values(
        by=["n_changes", "mut_type"], ascending=[False, True]
    ).reset_index(drop=True)
    return grouped[SPECTRUM_COLUMNS]
