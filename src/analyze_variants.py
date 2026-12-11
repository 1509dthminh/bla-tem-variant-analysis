from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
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
    df["aa_old"] = df["aa_old"].fillna("").astype(str).str.strip().str.upper()
    df["aa_new"] = df["aa_new"].fillna("").astype(str).str.strip().str.upper()
    blosum_col = df["blosum62"] if "blosum62" in df.columns else pd.Series(float("nan"), index=df.index)
    df["blosum62"] = pd.to_numeric(blosum_col, errors="coerce")

    ambler_col = df["ambler_position"] if "ambler_position" in df.columns else pd.Series(float("nan"), index=df.index)
    ambler_num = pd.to_numeric(ambler_col, errors="coerce")
    df["ambler"] = [
        int(val) if pd.notna(val) else seq_to_ambler(int(pos))
        for val, pos in zip(ambler_num, df["codon"])
    ]

    label_col = df["label"] if "label" in df.columns else pd.Series("", index=df.index)
    raw_labels = label_col.fillna("").astype(str).str.strip()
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


def _spread_x_positions(values: pd.Series, group_keys: pd.Series) -> list[float]:
    """Dàn nhẹ các điểm trùng tọa độ (x, y) theo trục x để không chồng lấp."""
    df_tmp = pd.DataFrame({"x": values, "y": group_keys, "idx": range(len(values))})
    offsets = [0.0] * len(values)
    for _, grp in df_tmp.groupby(["x", "y"]):
        k = len(grp)
        if k == 1:
            continue
        span = min(0.32, 0.07 * (k - 1))
        for pos, orig_idx in zip(np.linspace(-span, span, k), grp["idx"]):
            offsets[orig_idx] = float(pos)
    return [float(x) + dx for x, dx in zip(values, offsets)]


def _finalize_figure(
    fig: plt.Figure,
    ax: plt.Axes,
    xlabel: str,
    ylabel: str,
    title: str,
    out: Path,
    grid_axis: str = "both",
) -> Path:
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, axis=grid_axis, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_hotspot_lollipop(
    hotspots_df: pd.DataFrame,
    out_path: Path,
    seq_length: int = 286,
    top_n: int = 8,
) -> Path:
    """Vẽ biểu đồ lollipop số biến thể mang đột biến missense theo vị trí codon."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    if not hotspots_df.empty:
        top_df = hotspots_df.nlargest(top_n, "n_variants", keep="all")
        top_codons = set(top_df["codon"])
        is_top = hotspots_df["codon"].isin(top_codons)

        ax.vlines(
            hotspots_df["codon"],
            0,
            hotspots_df["n_variants"],
            color="#8a9bae",
            linewidth=1.1,
            alpha=0.85,
            zorder=2,
        )
        other_df = hotspots_df[~is_top]
        if not other_df.empty:
            ax.scatter(
                other_df["codon"],
                other_df["n_variants"],
                color="#1f77b4",
                s=26,
                zorder=3,
                label="Vị trí khác",
            )
        ax.scatter(
            top_df["codon"],
            top_df["n_variants"],
            color="#d62728",
            s=58,
            zorder=4,
            label=f"Top {len(top_df)} điểm nóng",
        )

        # Sắp theo codon để giãn nhãn các điểm nóng nằm sát nhau (ví dụ codon 236 và 237)
        top_sorted = top_df.sort_values("codon").reset_index(drop=True)
        prev_codon = None
        for _, row in top_sorted.iterrows():
            codon = int(row["codon"])
            y_val = int(row["n_variants"])
            dx, dy, ha = 0, 6, "center"
            if prev_codon is not None and abs(codon - prev_codon) <= 4:
                dx, dy, ha = 7, -3, "left"
            ax.annotate(
                f"{row['aa_ref']}{int(row['ambler'])} ({y_val})",
                xy=(codon, y_val),
                xytext=(dx, dy),
                textcoords="offset points",
                ha=ha,
                fontsize=8.5,
                fontweight="semibold",
                color="#9e1b1b",
            )
            prev_codon = codon

        max_x = max(seq_length, int(hotspots_df["codon"].max()) + 4)
        max_y = float(hotspots_df["n_variants"].max())
        ax.set_xlim(0, max_x + 2)
        ax.set_ylim(0, max(max_y * 1.18, 1.0))
        ax.legend(frameon=False, loc="upper left")
    else:
        ax.text(
            0.5,
            0.5,
            "Không có đột biến missense để vẽ",
            ha="center",
            va="center",
            transform=ax.transAxes,
            color="#666666",
        )
        ax.set_xlim(0, seq_length + 2)
        ax.set_ylim(0, 1)

    return _finalize_figure(
        fig,
        ax,
        xlabel="Vị trí codon trên TEM-1",
        ylabel="Số biến thể mang đột biến",
        title="Điểm nóng đột biến missense theo vị trí codon",
        out=out,
        grid_axis="y",
    )


def plot_freq_vs_blosum(
    sub_df: pd.DataFrame,
    out_path: Path,
    top_n: int = 8,
) -> Path:
    """Vẽ biểu đồ scatter tần suất biến thể theo điểm BLOSUM62 cho từng thay thế."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    valid = sub_df.dropna(subset=["blosum62"]).copy() if not sub_df.empty else pd.DataFrame()
    if not valid.empty:
        valid["x_plot"] = _spread_x_positions(valid["blosum62"], valid["n_variants"])
        top_df = valid.nlargest(top_n, "n_variants", keep="all")
        top_labels = set(top_df["label"])
        is_top = valid["label"].isin(top_labels)

        ax.axvline(0, color="#888888", linestyle="--", linewidth=1.0, alpha=0.7, zorder=1)
        other_df = valid[~is_top]
        if not other_df.empty:
            ax.scatter(
                other_df["x_plot"],
                other_df["n_variants"],
                color="#1f77b4",
                alpha=0.72,
                s=34,
                zorder=3,
                label="Thay thế khác",
            )
        ax.scatter(
            top_df["x_plot"],
            top_df["n_variants"],
            color="#d62728",
            s=58,
            zorder=4,
            label=f"Top {len(top_df)} thay thế phổ biến",
        )

        top_sorted = top_df.sort_values(["blosum62", "n_variants"], ascending=[True, False])
        for idx, (_, row) in enumerate(top_sorted.iterrows()):
            dx = 6 if idx % 2 == 0 else -6
            ha = "left" if dx > 0 else "right"
            ax.annotate(
                f"{row['label']} ({int(row['n_variants'])})",
                xy=(row["x_plot"], row["n_variants"]),
                xytext=(dx, 4),
                textcoords="offset points",
                ha=ha,
                fontsize=8.5,
                color="#9e1b1b",
            )

        min_x = int(np.floor(valid["blosum62"].min()))
        max_x = int(np.ceil(valid["blosum62"].max()))
        ax.set_xticks(range(min_x, max_x + 1))
        ax.set_xlim(min_x - 0.7, max_x + 0.7)
        ax.set_ylim(0, max(float(valid["n_variants"].max()) * 1.15, 1.0))
        ax.legend(frameon=False, loc="upper left")
    else:
        ax.text(
            0.5,
            0.5,
            "Không có dữ liệu BLOSUM62 để vẽ",
            ha="center",
            va="center",
            transform=ax.transAxes,
            color="#666666",
        )

    return _finalize_figure(
        fig,
        ax,
        xlabel="Điểm BLOSUM62",
        ylabel="Số biến thể mang thay thế",
        title="Tần suất thay thế amino acid theo điểm BLOSUM62",
        out=out,
        grid_axis="both",
    )


def analyze_variants(project_dir: Path | None = None) -> tuple[Path, Path, Path, Path]:
    """Chạy phân tích tổng hợp và xuất 2 bảng CSV cùng 2 biểu đồ vào results/."""
    root = Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)
    results_dir = root / "results"
    figures_dir = results_dir / "figures"
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    mutations_df, impact_df, reference = load_inputs(root)
    total_variants = int(mutations_df["variant"].nunique()) if not mutations_df.empty else 0

    spectrum_df = build_variant_spectrum(mutations_df)
    hotspots_df = build_hotspots(impact_df, total_variants=total_variants, reference=reference)
    sub_df = build_substitution_freq(impact_df)

    spectrum_path = results_dir / "variant_spectrum.csv"
    hotspots_path = results_dir / "hotspots.csv"
    spectrum_df.to_csv(spectrum_path, index=False)
    hotspots_df.to_csv(hotspots_path, index=False)

    lollipop_path = plot_hotspot_lollipop(hotspots_df, figures_dir / "hotspot_lollipop.png")
    blosum_path = plot_freq_vs_blosum(sub_df, figures_dir / "freq_vs_blosum.png")
    return spectrum_path, hotspots_path, lollipop_path, blosum_path


if __name__ == "__main__":
    s_path, h_path, l_path, b_path = analyze_variants()
    print(f"Đã lưu variant_spectrum.csv: {s_path}")
    print(f"Đã lưu hotspots.csv: {h_path}")
    print(f"Đã lưu hotspot_lollipop.png: {l_path}")
    print(f"Đã lưu freq_vs_blosum.png: {b_path}")
