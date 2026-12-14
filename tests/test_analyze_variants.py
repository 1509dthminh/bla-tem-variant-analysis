import pandas as pd
import sys
import pytest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analyze_variants import (
    HOTSPOT_COLUMNS,
    SPECTRUM_COLUMNS,
    SUBSTITUTION_COLUMNS,
    analyze_variants,
    build_hotspots,
    build_substitution_freq,
    build_variant_spectrum,
    load_inputs,
    plot_freq_vs_blosum,
    plot_hotspot_lollipop,
)


def test_build_variant_spectrum_counts_changes_and_unique_variants():
    df = pd.DataFrame(
        [
            {"variant": "TEM-2", "type": "missense"},
            {"variant": "TEM-2", "type": "missense"},
            {"variant": "TEM-2", "type": "synonymous"},
            {"variant": "TEM-3", "type": "missense"},
            {"variant": "TEM-239", "type": "inframe_insertion"},
        ]
    )
    out = build_variant_spectrum(df)
    assert list(out.columns) == SPECTRUM_COLUMNS
    assert list(out["mut_type"]) == ["missense", "inframe_insertion", "synonymous"]
    assert out.loc[out["mut_type"] == "missense", "n_changes"].item() == 3
    assert out.loc[out["mut_type"] == "missense", "n_variants"].item() == 2
    assert out["fraction"].sum() == pytest.approx(1.0)
    assert out.loc[out["mut_type"] == "missense", "fraction"].item() == pytest.approx(0.6)


def test_build_variant_spectrum_handles_empty_dataframe():
    empty = pd.DataFrame(columns=["variant", "type"])
    out = build_variant_spectrum(empty)
    assert list(out.columns) == SPECTRUM_COLUMNS
    assert len(out) == 0


def test_load_inputs_reads_csvs_and_allows_missing_reference(tmp_path):
    results_dir = tmp_path / "results"
    results_dir.mkdir()
    (results_dir / "mutations_protein.csv").write_text(
        "variant,aa_position,codon_old,codon_new,aa_old,aa_new,type,dna_position,length\n"
        "TEM-2,37,CAG,AAG,Q,K,missense,109,1\n",
        encoding="utf-8",
    )
    (results_dir / "protein_impact.csv").write_text(
        "variant,aa_position,ambler_position,label,aa_old,aa_new,type,blosum62,class_change,known_site\n"
        "TEM-2,37,39,Q39K,Q,K,missense,1,amide->basic,Q39K\n",
        encoding="utf-8",
    )
    muts_df, impact_df, ref_set = load_inputs(tmp_path)
    assert len(muts_df) == 1
    assert len(impact_df) == 1
    assert ref_set == set()


def test_build_hotspots_filters_missense_and_aggregates_metrics():
    df = pd.DataFrame(
        [
            {"variant": "TEM-2", "aa_position": "6", "ambler_position": "8", "label": "", "aa_old": "F", "aa_new": "F", "type": "synonymous", "blosum62": "", "known_site": ""},
            {"variant": "TEM-239", "aa_position": "5", "ambler_position": "7", "label": "", "aa_old": "", "aa_new": "", "type": "inframe_insertion", "blosum62": "", "known_site": ""},
            {"variant": "TEM-2", "aa_position": "162", "ambler_position": "164", "label": "R164S", "aa_old": "R", "aa_new": "S", "type": "missense", "blosum62": "-1", "known_site": "R164S"},
            {"variant": "TEM-2", "aa_position": "162", "ambler_position": "164", "label": "R164S", "aa_old": "R", "aa_new": "S", "type": "missense", "blosum62": "-1", "known_site": "R164S"},
            {"variant": "TEM-3", "aa_position": "162", "ambler_position": "164", "label": "R164H", "aa_old": "R", "aa_new": "H", "type": "missense", "blosum62": "2", "known_site": "R164H"},
            {"variant": "TEM-4", "aa_position": "162", "ambler_position": "164", "label": "R164H", "aa_old": "R", "aa_new": "H", "type": "missense", "blosum62": "2", "known_site": "R164H"},
            {"variant": "TEM-5", "aa_position": "162", "ambler_position": "164", "label": "R164C", "aa_old": "R", "aa_new": "C", "type": "missense", "blosum62": "-3", "known_site": "R164C"},
            {"variant": "TEM-3", "aa_position": "102", "ambler_position": "104", "label": "E104K", "aa_old": "E", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": "E104K"},
            {"variant": "TEM-4", "aa_position": "37", "ambler_position": "39", "label": "Q39K", "aa_old": "Q", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": "Q39K"},
        ]
    )
    ref = {(162, "R", "S"), (162, "R", "H"), (162, "R", "C"), (102, "E", "K"), (37, "Q", "K")}
    out = build_hotspots(df, total_variants=5, reference=ref)

    assert list(out.columns) == HOTSPOT_COLUMNS
    assert list(out["codon"]) == [162, 37, 102]

    top = out.iloc[0]
    assert top["ambler"] == 164
    assert top["aa_ref"] == "R"
    assert top["n_variants"] == 4
    assert top["frac_variants"] == pytest.approx(0.8)
    assert top["n_distinct_alts"] == 3
    assert top["alts"] == "H;C;S"
    assert top["mean_blosum62"] == pytest.approx(0.0)
    assert top["known_site"] == "R164H;R164C;R164S"


def test_build_hotspots_matches_reference_strictly_and_computes_fallback_ambler():
    df = pd.DataFrame(
        [
            {"variant": "TEM-2", "aa_position": "162", "ambler_position": "164", "label": "R164S", "aa_old": "R", "aa_new": "S", "type": "missense", "blosum62": "-1", "known_site": "R164S"},
            {"variant": "TEM-3", "aa_position": "162", "ambler_position": "164", "label": "R164C", "aa_old": "R", "aa_new": "C", "type": "missense", "blosum62": "-3", "known_site": "R164C"},
            {"variant": "TEM-4", "aa_position": "236", "ambler_position": "", "label": "", "aa_old": "G", "aa_new": "S", "type": "missense", "blosum62": "0", "known_site": "G238S"},
        ]
    )
    partial_ref = {(162, "R", "S")}
    out = build_hotspots(df, total_variants=3, reference=partial_ref)

    by_codon = out.set_index("codon")
    assert by_codon.loc[162, "known_site"] == "R164S"
    assert by_codon.loc[236, "ambler"] == 238
    assert by_codon.loc[236, "known_site"] == ""

    no_ref = build_hotspots(df, total_variants=3, reference=None)
    assert all(val == "" for val in no_ref["known_site"])


def test_build_hotspots_and_sub_freq_when_no_missense():
    syn_only = pd.DataFrame(
        [{"variant": "TEM-2", "aa_position": "6", "ambler_position": "8", "label": "", "aa_old": "F", "aa_new": "F", "type": "synonymous", "blosum62": "", "known_site": ""}]
    )
    empty = pd.DataFrame(columns=syn_only.columns)

    for df in (syn_only, empty):
        hot = build_hotspots(df, total_variants=0)
        sub = build_substitution_freq(df)
        assert list(hot.columns) == HOTSPOT_COLUMNS
        assert len(hot) == 0
        assert list(sub.columns) == SUBSTITUTION_COLUMNS
        assert len(sub) == 0


def test_build_substitution_freq_counts_distinct_variants_per_label():
    df = pd.DataFrame(
        [
            {"variant": "TEM-3", "aa_position": "102", "ambler_position": "104", "label": "E104K", "aa_old": "E", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": ""},
            {"variant": "TEM-3", "aa_position": "102", "ambler_position": "104", "label": "E104K", "aa_old": "E", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": ""},
            {"variant": "TEM-4", "aa_position": "102", "ambler_position": "104", "label": "E104K", "aa_old": "E", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": ""},
            {"variant": "TEM-5", "aa_position": "236", "ambler_position": "", "label": "", "aa_old": "G", "aa_new": "S", "type": "missense", "blosum62": "0", "known_site": ""},
            {"variant": "TEM-2", "aa_position": "6", "ambler_position": "8", "label": "", "aa_old": "F", "aa_new": "F", "type": "synonymous", "blosum62": "", "known_site": ""},
        ]
    )
    out = build_substitution_freq(df)
    assert list(out.columns) == SUBSTITUTION_COLUMNS
    assert list(out["label"]) == ["E104K", "G238S"]
    assert list(out["n_variants"]) == [2, 1]
    assert list(out["blosum62"]) == [1.0, 0.0]


def test_plot_functions_create_nonempty_pngs_and_handle_empty_data(tmp_path):
    hot_df = pd.DataFrame(
        [
            {
                "codon": 162,
                "ambler": 164,
                "aa_ref": "R",
                "n_variants": 61,
                "frac_variants": 0.264069,
                "n_distinct_alts": 3,
                "alts": "S;H;C",
                "mean_blosum62": -0.770492,
                "known_site": "R164S;R164H;R164C",
            },
            {
                "codon": 102,
                "ambler": 104,
                "aa_ref": "E",
                "n_variants": 53,
                "frac_variants": 0.229437,
                "n_distinct_alts": 1,
                "alts": "K",
                "mean_blosum62": 1.0,
                "known_site": "E104K",
            },
        ]
    )
    sub_df = pd.DataFrame(
        [
            {"label": "E104K", "codon": 102, "ambler": 104, "aa_old": "E", "aa_new": "K", "blosum62": 1.0, "n_variants": 53},
            {"label": "R164S", "codon": 162, "ambler": 164, "aa_old": "R", "aa_new": "S", "blosum62": -1.0, "n_variants": 36},
            {"label": "R164H", "codon": 162, "ambler": 164, "aa_old": "R", "aa_new": "H", "blosum62": 0.0, "n_variants": 18},
        ]
    )

    for label, h_data, s_data in [
        ("populated", hot_df, sub_df),
        ("empty", pd.DataFrame(columns=HOTSPOT_COLUMNS), pd.DataFrame(columns=SUBSTITUTION_COLUMNS)),
    ]:
        lol_path = plot_hotspot_lollipop(h_data, tmp_path / label / "hotspot_lollipop.png")
        blo_path = plot_freq_vs_blosum(s_data, tmp_path / label / "freq_vs_blosum.png")
        for fig_path in (lol_path, blo_path):
            assert fig_path.exists()
            data = fig_path.read_bytes()
            assert len(data) > 0
            assert data[:4] == b"\x89PNG"


def test_analyze_variants_end_to_end_creates_all_four_outputs(tmp_path):
    results_dir = tmp_path / "results"
    results_dir.mkdir()
    (results_dir / "mutations_protein.csv").write_text(
        "variant,aa_position,codon_old,codon_new,aa_old,aa_new,type,dna_position,length\n"
        "TEM-2,6,TTT,TTC,F,F,synonymous,18,1\n"
        "TEM-2,162,CGT,AGT,R,S,missense,484,1\n"
        "TEM-3,102,GAG,AAG,E,K,missense,304,1\n"
        "TEM-3,162,CGT,AGT,R,S,missense,484,1\n"
        "TEM-239,5,,,,,inframe_insertion,13,3\n",
        encoding="utf-8",
    )
    (results_dir / "protein_impact.csv").write_text(
        "variant,aa_position,ambler_position,label,aa_old,aa_new,type,blosum62,class_change,known_site\n"
        "TEM-2,6,8,,F,F,synonymous,,,\n"
        "TEM-2,162,164,R164S,R,S,missense,-1,basic->hydroxyl,R164S\n"
        "TEM-3,102,104,E104K,E,K,missense,1,acidic->basic,E104K\n"
        "TEM-3,162,164,R164S,R,S,missense,-1,basic->hydroxyl,R164S\n"
        "TEM-239,5,7,,,,inframe_insertion,,,\n",
        encoding="utf-8",
    )
    (results_dir / "reference_mutations.csv").write_text(
        "variant,aa_position,aa_old,aa_new\n"
        "TEM-2,162,R,S\n",
        encoding="utf-8",
    )

    spectrum_path, hotspots_path, lollipop_path, blosum_path = analyze_variants(project_dir=tmp_path)

    assert spectrum_path == results_dir / "variant_spectrum.csv"
    assert hotspots_path == results_dir / "hotspots.csv"
    assert lollipop_path == results_dir / "figures" / "hotspot_lollipop.png"
    assert blosum_path == results_dir / "figures" / "freq_vs_blosum.png"

    spec = pd.read_csv(spectrum_path, keep_default_na=False)
    assert list(spec.columns) == SPECTRUM_COLUMNS
    assert spec.loc[spec["mut_type"] == "missense", "n_changes"].item() == 3
    assert spec.loc[spec["mut_type"] == "missense", "n_variants"].item() == 2
    assert spec.loc[spec["mut_type"] == "missense", "fraction"].item() == pytest.approx(0.6)

    hot = pd.read_csv(hotspots_path, keep_default_na=False)
    assert list(hot.columns) == HOTSPOT_COLUMNS
    assert list(hot["codon"]) == [162, 102]
    assert hot.loc[hot["codon"] == 162, "frac_variants"].item() == pytest.approx(2 / 3, abs=1e-5)
    assert hot.loc[hot["codon"] == 162, "known_site"].item() == "R164S"
    assert hot.loc[hot["codon"] == 102, "frac_variants"].item() == pytest.approx(1 / 3, abs=1e-5)
    assert hot.loc[hot["codon"] == 102, "known_site"].item() == ""

    for fig_path in (lollipop_path, blosum_path):
        assert fig_path.exists()
        assert fig_path.read_bytes()[:4] == b"\x89PNG"


def test_build_hotspots_and_sub_freq_handle_nan_none_labels_and_nonnumeric_blosum():
    df = pd.DataFrame(
        [
            {"variant": "TEM-2", "aa_position": 102, "ambler_position": None, "label": None, "aa_old": "E", "aa_new": "K", "type": "missense", "blosum62": "1", "known_site": None},
            {"variant": "TEM-3", "aa_position": 236, "ambler_position": float("nan"), "label": float("nan"), "aa_old": "G", "aa_new": "S", "type": "missense", "blosum62": "invalid", "known_site": float("nan")},
        ]
    )
    hot = build_hotspots(df, total_variants=2, reference={(102, "E", "K"), (236, "G", "S")})
    by_codon = hot.set_index("codon")
    assert by_codon.loc[102, "ambler"] == 104
    assert by_codon.loc[102, "known_site"] == "E104K"
    assert by_codon.loc[236, "ambler"] == 238
    assert by_codon.loc[236, "known_site"] == "G238S"
    assert pd.isna(by_codon.loc[236, "mean_blosum62"])

    sub = build_substitution_freq(df)
    assert set(sub["label"]) == {"E104K", "G238S"}


def test_plot_hotspot_lollipop_highlights_all_tied_top_hotspots(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    captured_axes = []
    real_subplots = plt.subplots

    def spy_subplots(*args, **kwargs):
        fig, ax = real_subplots(*args, **kwargs)
        captured_axes.append(ax)
        return fig, ax

    monkeypatch.setattr(plt, "subplots", spy_subplots)

    hot_df = pd.DataFrame(
        [
            {"codon": 19, "ambler": 21, "aa_ref": "L", "n_variants": 19},
            {"codon": 102, "ambler": 104, "aa_ref": "E", "n_variants": 53},
            {"codon": 261, "ambler": 265, "aa_ref": "T", "n_variants": 19},
        ]
    )
    out = plot_hotspot_lollipop(hot_df, tmp_path / "tied.png", top_n=2)
    assert out.exists()
    texts = [t.get_text() for t in captured_axes[0].texts]
    assert "E104 (53)" in texts
    assert "L21 (19)" in texts
    assert "T265 (19)" in texts


def test_analyze_variants_zero_missense_end_to_end(tmp_path):
    results_dir = tmp_path / "results"
    results_dir.mkdir()
    (results_dir / "mutations_protein.csv").write_text(
        "variant,aa_position,codon_old,codon_new,aa_old,aa_new,type,dna_position,length\n"
        "TEM-2,6,TTT,TTC,F,F,synonymous,18,1\n",
        encoding="utf-8",
    )
    (results_dir / "protein_impact.csv").write_text(
        "variant,aa_position,ambler_position,label,aa_old,aa_new,type,blosum62,class_change,known_site\n"
        "TEM-2,6,8,,F,F,synonymous,,,\n",
        encoding="utf-8",
    )

    spectrum_path, hotspots_path, lollipop_path, blosum_path = analyze_variants(project_dir=tmp_path)
    hot = pd.read_csv(hotspots_path, keep_default_na=False)
    assert list(hot.columns) == HOTSPOT_COLUMNS
    assert len(hot) == 0
    assert spectrum_path.exists()
    assert lollipop_path.read_bytes()[:4] == b"\x89PNG"
    assert blosum_path.read_bytes()[:4] == b"\x89PNG"
