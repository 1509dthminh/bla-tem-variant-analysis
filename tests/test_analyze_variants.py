import pandas as pd
import pytest

from analyze_variants import SPECTRUM_COLUMNS, build_variant_spectrum, load_inputs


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
