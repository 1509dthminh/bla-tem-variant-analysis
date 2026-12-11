import pandas as pd
import pytest

from analyze_variants import (
    HOTSPOT_COLUMNS,
    SPECTRUM_COLUMNS,
    SUBSTITUTION_COLUMNS,
    build_hotspots,
    build_substitution_freq,
    build_variant_spectrum,
    load_inputs,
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
            {"variant": "TEM-3", "aa_position": "162", "ambler_position": "164", "label": "R164H", "aa_old": "R", "aa_new": "H", "type": "missense", "blosum62": "0", "known_site": "R164H"},
            {"variant": "TEM-4", "aa_position": "162", "ambler_position": "164", "label": "R164H", "aa_old": "R", "aa_new": "H", "type": "missense", "blosum62": "0", "known_site": "R164H"},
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
    assert top["mean_blosum62"] == pytest.approx(-1.0)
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
