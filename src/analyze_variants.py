from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: F401
import pandas as pd

from protein_impact import load_reference, seq_to_ambler

SPECTRUM_COLUMNS = ["mut_type", "n_changes", "n_variants", "fraction"]
HOTSPOT_COLUMNS = [
    "codon",
    "ambler",
    "aa_ref",
    "n_variants",
    "frac_variants",
    "n_distinct_alts",
    "alts",
    "mean_blosum62",
    "known_site",
]
SUBSTITUTION_COLUMNS = [
    "label",
    "codon",
    "ambler",
    "aa_old",
    "aa_new",
    "blosum62",
    "n_variants",
]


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


def _prepare_missense(impact_df: pd.DataFrame) -> pd.DataFrame:
    """Lọc dòng missense, chuẩn hóa kiểu số và điền vị trí Ambler/nhãn nếu thiếu."""
    if impact_df.empty or "type" not in impact_df.columns:
        return pd.DataFrame()

    df = impact_df[impact_df["type"] == "missense"].copy()
    if df.empty:
        return df

    df["codon"] = pd.to_numeric(df["aa_position"], errors="coerce")
    df = df.dropna(subset=["codon"]).copy()
    if df.empty:
        return df

    df["codon"] = df["codon"].astype(int)
    df["aa_old"] = df["aa_old"].astype(str).str.strip().str.upper()
    df["aa_new"] = df["aa_new"].astype(str).str.strip().str.upper()
    df["blosum62"] = pd.to_numeric(df["blosum62"], errors="coerce")

    ambler_num = pd.to_numeric(df["ambler_position"], errors="coerce")
    df["ambler"] = [
        int(val) if pd.notna(val) else seq_to_ambler(int(pos))
        for val, pos in zip(ambler_num, df["codon"])
    ]

    raw_labels = df["label"].astype(str).str.strip()
    df["label"] = [
        lbl if lbl else f"{old}{amb}{new}"
        for lbl, old, amb, new in zip(raw_labels, df["aa_old"], df["ambler"], df["aa_new"])
    ]
    return df.drop_duplicates(subset=["variant", "codon", "aa_new"]).reset_index(drop=True)


def _ordered_unique_values(df: pd.DataFrame, col: str) -> list[str]:
    if df.empty:
        return []
    counts = (
        df.groupby(col)["variant"]
        .nunique()
        .reset_index(name="cnt")
        .sort_values(by=["cnt", col], ascending=[False, True])
    )
    return list(counts[col])


def build_hotspots(
    impact_df: pd.DataFrame,
    total_variants: int,
    reference: set[tuple[int, str, str]] | None = None,
) -> pd.DataFrame:
    """Tổng hợp điểm nóng đột biến missense theo từng codon."""
    missense = _prepare_missense(impact_df)
    if missense.empty:
        return pd.DataFrame(columns=HOTSPOT_COLUMNS)
    if total_variants <= 0:
        raise ValueError("total_variants phải > 0 khi có dữ liệu missense")

    ref_set = reference or set()
    rows: list[dict] = []
    for codon, group in missense.groupby("codon", sort=True):
        alts = _ordered_unique_values(group, "aa_new")
        matched = group[
            group.apply(
                lambda r: (int(codon), r["aa_old"], r["aa_new"]) in ref_set,
                axis=1,
            )
        ]
        known = ";".join(_ordered_unique_values(matched, "label"))

        n_vars = int(group["variant"].nunique())
        mean_blosum = group["blosum62"].dropna().mean()
        rows.append(
            {
                "codon": int(codon),
                "ambler": int(group["ambler"].iloc[0]),
                "aa_ref": str(group["aa_old"].iloc[0]),
                "n_variants": n_vars,
                "frac_variants": round(n_vars / total_variants, 6),
                "n_distinct_alts": len(alts),
                "alts": ";".join(alts),
                "mean_blosum62": round(float(mean_blosum), 6) if pd.notna(mean_blosum) else float("nan"),
                "known_site": known,
            }
        )

    out = pd.DataFrame(rows, columns=HOTSPOT_COLUMNS)
    return out.sort_values(by=["n_variants", "codon"], ascending=[False, True]).reset_index(drop=True)


def build_substitution_freq(impact_df: pd.DataFrame) -> pd.DataFrame:
    """Đếm số biến thể cho từng thay thế amino acid cụ thể (theo label)."""
    missense = _prepare_missense(impact_df)
    if missense.empty:
        return pd.DataFrame(columns=SUBSTITUTION_COLUMNS)

    grouped = (
        missense.groupby("label", as_index=False)
        .agg(
            codon=("codon", "first"),
            ambler=("ambler", "first"),
            aa_old=("aa_old", "first"),
            aa_new=("aa_new", "first"),
            blosum62=("blosum62", "first"),
            n_variants=("variant", "nunique"),
        )
        .sort_values(by=["n_variants", "blosum62", "label"], ascending=[False, True, True])
        .reset_index(drop=True)
    )
    return grouped[SUBSTITUTION_COLUMNS]
