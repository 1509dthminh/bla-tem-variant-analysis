# Analyze Variants Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build `src/analyze_variants.py` (plus `requirements.txt` and tests) to aggregate `mutations_protein.csv`, `protein_impact.csv`, and `reference_mutations.csv` into `variant_spectrum.csv`, `hotspots.csv`, `hotspot_lollipop.png`, and `freq_vs_blosum.png`.

**Architecture:** A single focused module `src/analyze_variants.py` separates `pandas`-based loading/aggregation (`load_inputs`, `build_variant_spectrum`, `build_hotspots`, `build_substitution_freq`) from `matplotlib` (`Agg` backend) plotting (`plot_hotspot_lollipop`, `plot_freq_vs_blosum`) and the `analyze_variants(project_dir=None)` runner. Existing Ambler numbering and reference loading helpers in `src/protein_impact.py` are reused instead of duplicated.

**Tech Stack:** Python 3.10+, `pandas`, `matplotlib` (`Agg`), `pytest`, existing `src/protein_impact.py`.

**Spec:** [docs/superpowers/specs/2026-12-11-analyze-variants-design.md](../specs/2026-12-11-analyze-variants-design.md)

## Global Constraints
- Read existing inputs only from `results/mutations_protein.csv`, `results/protein_impact.csv`, and `results/reference_mutations.csv`; do not modify `main.py`, `run_classify.py`, or `run_impact.py`.
- Output exact paths: `results/variant_spectrum.csv`, `results/hotspots.csv`, `results/figures/hotspot_lollipop.png`, `results/figures/freq_vs_blosum.png`, and `requirements.txt` at repo root.
- `hotspots.csv` and `hotspot_lollipop.png` analyze `type == "missense"` only (do not include `synonymous` or indels).
- Denominator `total_variants` for `frac_variants` is the count of distinct variants in `mutations_protein.csv` (`231` on repo data, including `TEM-239`), not only missense variants (`230`).
- Entrypoint `analyze_variants(project_dir: Path | None = None)` must accept `project_dir` for `tmp_path` isolation, and plotting must use `matplotlib.use("Agg")`.

## Review Focus
1. **Duplicate `(variant, type)` or `(variant, aa_position)` / `(variant, label)` rows:** `n_variants` must count `nunique` variants, never raw row count, so `frac_variants` never exceeds `1.0`.
2. **Variants without missense events (e.g., `TEM-239` with only `inframe_insertion`):** `total_variants` must include all variants in `mutations_protein.csv`, keeping `frac_variants = n_variants / total_variants`.
3. **Partial or missing `reference_mutations.csv`:** `known_site` in `hotspots.csv` must match `(aa_position, aa_old, aa_new)` strictly against `reference_mutations.csv` (not trust pre-filled `protein_impact.csv` blindly) and return `""` when unmatched or missing.
4. **Empty inputs or zero `missense` rows:** All table builders and plotters must return empty DataFrames with exact headers and valid PNG files without `ZeroDivisionError` or empty-plot errors.
5. **Missing `ambler_position` / `label` or string `blosum62` values in `protein_impact.csv`:** Coerce numeric columns cleanly and derive fallback `ambler` via `protein_impact.seq_to_ambler` and `label` as `f"{aa_old}{ambler}{aa_new}"`.

---

### Task 1: Project `requirements.txt`, Input Loader, and Variant Spectrum Table

**Files:**
- Create: `requirements.txt`
- Create: `src/analyze_variants.py`
- Test: `tests/test_analyze_variants.py`

**Interfaces:**
- Produces in `src/analyze_variants.py`:
  - `SPECTRUM_COLUMNS = ["mut_type", "n_changes", "n_variants", "fraction"]`
  - `load_inputs(project_dir: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame, set[tuple[int, str, str]]]`
  - `build_variant_spectrum(mutations_df: pd.DataFrame) -> pd.DataFrame`

- [ ] **Step 1: Add `requirements.txt` at repo root and verify `pytest` is available**

Create `requirements.txt` listing `pandas`, `matplotlib`, `biopython`, and `pytest`. Check whether `python -m pytest --version` succeeds; if `pytest` is missing in the active Python, note it before running tests.

- [ ] **Step 2: Write failing tests for `load_inputs` and `build_variant_spectrum` in `tests/test_analyze_variants.py`**

```python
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
    assert list(out["mut_type"]) == ["missense", "synonymous", "inframe_insertion"]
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
```

- [ ] **Step 3: Run test to verify it fails**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'analyze_variants'`.

- [ ] **Step 4: Implement `SPECTRUM_COLUMNS`, `load_inputs`, and `build_variant_spectrum` in `src/analyze_variants.py`**

- Use `matplotlib.use("Agg")` at module top before importing `pyplot`.
- `load_inputs(project_dir: Path | None = None)`: resolve `project_dir` defaulting to `Path(__file__).resolve().parent.parent`, read `results/mutations_protein.csv` and `results/protein_impact.csv` via `pd.read_csv(..., keep_default_na=False)`, and load `results/reference_mutations.csv` via `protein_impact.load_reference` if present (else `set()`).
- `build_variant_spectrum(mutations_df: pd.DataFrame)`: group by `"type"` (`n_changes = ("variant", "size")`, `n_variants = ("variant", "nunique")`), compute `fraction = round(n_changes / total_changes, 6)`, sort by `n_changes` descending then `mut_type` ascending; return empty DataFrame with `SPECTRUM_COLUMNS` if input is empty.

- [ ] **Step 5: Run tests to verify Task 1 passes**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Expected: PASS (3 passed).

- [ ] **Step 6: Commit Task 1**

```bash
git add requirements.txt src/analyze_variants.py tests/test_analyze_variants.py
git commit -m "feat: add variant spectrum loader and aggregation"
```

---

### Task 2: Hotspot Table (`hotspots.csv`) and Substitution Frequency Table

**Files:**
- Modify: `src/analyze_variants.py`
- Modify: `tests/test_analyze_variants.py`

**Interfaces:**
- Consumes: `protein_impact.seq_to_ambler`
- Produces in `src/analyze_variants.py`:
  - `HOTSPOT_COLUMNS = ["codon", "ambler", "aa_ref", "n_variants", "frac_variants", "n_distinct_alts", "alts", "mean_blosum62", "known_site"]`
  - `SUBSTITUTION_COLUMNS = ["label", "codon", "ambler", "aa_old", "aa_new", "blosum62", "n_variants"]`
  - `build_hotspots(impact_df: pd.DataFrame, total_variants: int, reference: set[tuple[int, str, str]] | None = None) -> pd.DataFrame`
  - `build_substitution_freq(impact_df: pd.DataFrame) -> pd.DataFrame`

- [ ] **Step 1: Write failing tests for `build_hotspots` and `build_substitution_freq` in `tests/test_analyze_variants.py`**

Include tests covering every Review Focus condition:
1. `test_build_hotspots_filters_missense_and_aggregates_metrics`: verifies `synonymous` and `inframe_insertion` are excluded, `total_variants` includes non-missense variants (`frac_variants = n_variants / total_variants`), duplicate `(variant, aa_position)` counts as 1 variant, `alts` are ordered by variant frequency descending then alphabetically joined by `";"`, `mean_blosum62` matches average, and rows sort by `n_variants` desc then `codon` asc.
2. `test_build_hotspots_matches_reference_strictly_and_computes_fallback_ambler`: verifies `known_site` contains only substitutions present in `reference` (ignoring pre-filled `protein_impact["known_site"]` if absent from `reference`), returns `""` when none match, and computes `ambler` via `seq_to_ambler` when `ambler_position` is blank.
3. `test_build_hotspots_and_sub_freq_when_no_missense`: verifies empty DataFrames with exact `HOTSPOT_COLUMNS` / `SUBSTITUTION_COLUMNS` when input has only `synonymous` or is empty.
4. `test_build_substitution_freq_counts_distinct_variants_per_label`: verifies one row per unique `label` (with fallback label generation if blank), numeric `blosum62`, and `n_variants` using `nunique`.

- [ ] **Step 2: Run tests to verify they fail**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Expected: FAIL with `ImportError` for `HOTSPOT_COLUMNS`, `build_hotspots`, `build_substitution_freq`.

- [ ] **Step 3: Implement `HOTSPOT_COLUMNS`, `SUBSTITUTION_COLUMNS`, `build_hotspots`, and `build_substitution_freq` in `src/analyze_variants.py`**

- Add a small shared helper `_prepare_missense(impact_df: pd.DataFrame) -> pd.DataFrame` that filters `type == "missense"`, coerces `aa_position` and `blosum62` to numeric, fills missing `ambler_position` with `seq_to_ambler(int(pos))`, and fills missing `label` with `f"{aa_old}{ambler}{aa_new}"` (no duplicated filtering/coercion between `build_hotspots` and `build_substitution_freq`).
- In `build_hotspots`: guard `total_variants <= 0` when empty; group by `aa_position`; format `alts` ordered by `(-nunique_variants, aa_new)` joined by `";"`; compute `known_site` from unique `(codon, aa_old, aa_new, label)` pairs present in `reference` (ordered by frequency desc then label asc, joined by `";"`, or `""` when `reference` is `None`/empty); round `frac_variants` and `mean_blosum62` to 6 decimals; sort by `[-n_variants, codon]`.
- In `build_substitution_freq`: group missense rows by `label` keeping `codon`, `ambler`, `aa_old`, `aa_new`, `blosum62`, and `n_variants = ("variant", "nunique")`, sorted by `[-n_variants, blosum62, label]`.

- [ ] **Step 4: Run tests to verify Task 2 passes**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Expected: PASS (all Task 1 & Task 2 tests pass).

- [ ] **Step 5: Commit Task 2**

```bash
git add src/analyze_variants.py tests/test_analyze_variants.py
git commit -m "feat: add hotspot and substitution frequency aggregation"
```

---

### Task 3: Lollipop & Scatter Figures, Runner (`analyze_variants`), and Output Verification

**Files:**
- Modify: `src/analyze_variants.py`
- Modify: `tests/test_analyze_variants.py`
- Generate: `results/variant_spectrum.csv`, `results/hotspots.csv`, `results/figures/hotspot_lollipop.png`, `results/figures/freq_vs_blosum.png`

**Interfaces:**
- Consumes: `load_inputs`, `build_variant_spectrum`, `build_hotspots`, `build_substitution_freq`
- Produces in `src/analyze_variants.py`:
  - `plot_hotspot_lollipop(hotspots_df: pd.DataFrame, out_path: Path, seq_length: int = 286, top_n: int = 8) -> Path`
  - `plot_freq_vs_blosum(sub_df: pd.DataFrame, out_path: Path, top_n: int = 8) -> Path`
  - `analyze_variants(project_dir: Path | None = None) -> tuple[Path, Path, Path, Path]`

- [ ] **Step 1: Write failing tests for plotting and end-to-end `analyze_variants` in `tests/test_analyze_variants.py`**

- `test_plot_functions_create_nonempty_pngs_and_handle_empty_data(tmp_path)`: call `plot_hotspot_lollipop` and `plot_freq_vs_blosum` with both sample data and empty DataFrames (`HOTSPOT_COLUMNS`, `SUBSTITUTION_COLUMNS`), asserting every output file exists and has size `> 0` and PNG signature `\x89PNG`.
- `test_analyze_variants_end_to_end_creates_all_four_outputs(tmp_path)`: populate `tmp_path/results/{mutations_protein,protein_impact,reference_mutations}.csv` (including one non-missense-only variant so `total_variants` differs from missense variant count), run `analyze_variants(project_dir=tmp_path)`, assert all 4 files exist at exact paths (`variant_spectrum.csv`, `hotspots.csv`, `figures/hotspot_lollipop.png`, `figures/freq_vs_blosum.png`) and read back CSV headers and expected values.

- [ ] **Step 2: Run tests to verify they fail**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Expected: FAIL with `ImportError` for `plot_hotspot_lollipop`, `plot_freq_vs_blosum`, `analyze_variants`.

- [ ] **Step 3: Implement `plot_hotspot_lollipop`, `plot_freq_vs_blosum`, `analyze_variants`, and `__main__` block in `src/analyze_variants.py`**

- `plot_hotspot_lollipop`: create parent dir, draw lollipop chart (`vlines` + `scatter`) with `x = codon` (limits `1..seq_length`), `y = n_variants`, highlight and annotate top `top_n` hotspots using Ambler labels (`f"{aa_ref}{ambler}"`), handle empty `hotspots_df` gracefully, save at `dpi=200`, and `plt.close(fig)`.
- `plot_freq_vs_blosum`: create parent dir, scatter one point per unique substitution (`label`) with `x = blosum62` (deterministic slight x-jitter seeded/indexed within a BLOSUM62 integer column so overlapping substitutions remain visible while tick marks stay exact integers) and `y = n_variants`, annotate top `top_n` substitutions by `label`, handle empty `sub_df` gracefully, save at `dpi=200`, and `plt.close(fig)`.
- `analyze_variants(project_dir=None)`: run `load_inputs`, compute `total_variants = muts_df["variant"].nunique()`, build the three DataFrames, write `results/variant_spectrum.csv` and `results/hotspots.csv` (`index=False`), render both figures under `results/figures/`, and return `(spectrum_path, hotspots_path, lollipop_path, blosum_path)`.

- [ ] **Step 4: Run unit tests and generate real outputs**

Run: `python -m pytest tests/test_analyze_variants.py -v`
Run: `python src/analyze_variants.py`
Run full suite: `python -m pytest -v`
Expected: All tests in `tests/test_analyze_variants.py` pass; `src/analyze_variants.py` generates all 4 outputs in `results/`. Note any existing test failures in unrelated tests (e.g., if `biopython` is not installed in the active interpreter) truthfully.

- [ ] **Step 5: Inspect generated CSVs and PNGs and commit**

Verify `results/variant_spectrum.csv`, `results/hotspots.csv`, `results/figures/hotspot_lollipop.png`, and `results/figures/freq_vs_blosum.png` (check row counts, headers, and visual layout of both PNGs).

```bash
git add src/analyze_variants.py tests/test_analyze_variants.py results/variant_spectrum.csv results/hotspots.csv results/figures/hotspot_lollipop.png results/figures/freq_vs_blosum.png
git commit -m "feat: add variant spectrum and hotspot analysis plots"
```
