import csv
import random
import tracemalloc
import types
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import benchmark_align as ba
import pytest
COLUMNS = ["kind", "m", "n", "cells", "repeats",
           "time_s", "time_per_cell_us", "peak_memory_kb"]
# sinh data 
class TestRandomSequences:
    def test_dna_length_and_alphabet(self):
        s = ba.random_dna(200, random.Random(1))
        assert len(s) == 200
        assert set(s) <= set("ACGT")

    def test_protein_length_and_alphabet(self):
        s = ba.random_protein(200, random.Random(1))
        assert len(s) == 200
        assert set(s) <= set("ACDEFGHIKLMNPQRSTVWY")

    def test_zero_length_is_empty(self):
        assert ba.random_dna(0, random.Random(1)) == ""
        assert ba.random_protein(0, random.Random(1)) == ""

    def test_negative_length_raises(self):
        with pytest.raises(ValueError):
            ba.random_dna(-1, random.Random(1))
        with pytest.raises(ValueError):
            ba.random_protein(-1, random.Random(1))

    def test_same_seed_same_sequence(self):
        assert ba.random_dna(80, random.Random(7)) == ba.random_dna(80, random.Random(7))
        assert ba.random_protein(80, random.Random(7)) == ba.random_protein(80, random.Random(7))

    def test_different_seed_different_sequence(self):
        assert ba.random_dna(80, random.Random(1)) != ba.random_dna(80, random.Random(2))

    def test_long_sequence_uses_all_letters(self):
        # 2000 ký tự mà thiếu một chữ cái thì bộ sinh có vấn đề
        assert set(ba.random_dna(2000, random.Random(3))) == set("ACGT")
        assert len(set(ba.random_protein(2000, random.Random(3)))) == 20


# ---------- đo đạc ----------
class TestMeasurement:
    def test_time_call_positive_float(self):
        t = ba.time_call(lambda: sum(range(1000)), repeats=2)
        assert isinstance(t, float) and t > 0

    def test_time_call_runs_warmup_plus_repeats(self):
        calls = []
        ba.time_call(lambda: calls.append(1), repeats=3)
        assert len(calls) == 4          # 1 lần khởi động + 3 lần đo

    def test_time_call_returns_minimum(self, monkeypatch):
        # đồng hồ giả: 3 lần đo kéo dài 5, 2, 9 giây -> phải trả 2
        ticks = iter([0, 5, 10, 12, 20, 29])
        fake_time = types.SimpleNamespace(perf_counter=lambda: next(ticks))
        monkeypatch.setattr(ba, "time", fake_time)   # chỉ thay trong benchmark_align
        assert ba.time_call(lambda: None, repeats=3) == 2

    def test_peak_memory_is_number_in_kb(self):
        kb = ba.peak_memory_kb(lambda: [0] * 100_000)
        assert isinstance(kb, float)
        assert kb > 100          # 100k phần tử * 8 byte ~ 781 KB

    def test_peak_memory_grows_with_allocation(self):
        small = ba.peak_memory_kb(lambda: [0] * 1_000)
        big = ba.peak_memory_kb(lambda: [0] * 100_000)
        assert big > small

    def test_peak_memory_stops_tracing(self):
        ba.peak_memory_kb(lambda: [0] * 10)
        assert not tracemalloc.is_tracing()


# ---------- hồi quy log-log ----------
class TestFitLoglogSlope:
    XS = [100, 200, 400, 800]

    def test_quadratic_gives_2(self):
        ys = [3e-7 * x ** 2 for x in self.XS]
        assert ba.fit_loglog_slope(self.XS, ys) == pytest.approx(2.0, abs=1e-9)

    def test_linear_gives_1(self):
        ys = [5e-6 * x for x in self.XS]
        assert ba.fit_loglog_slope(self.XS, ys) == pytest.approx(1.0, abs=1e-9)

    def test_constant_gives_0(self):
        assert ba.fit_loglog_slope(self.XS, [0.5] * 4) == pytest.approx(0.0, abs=1e-9)

    def test_scale_does_not_change_slope(self):
        a = ba.fit_loglog_slope(self.XS, [x ** 2 for x in self.XS])
        b = ba.fit_loglog_slope(self.XS, [1e-9 * x ** 2 for x in self.XS])
        assert a == pytest.approx(b)

    def test_noisy_quadratic_close_to_2(self):
        ys = [1e-7 * x ** 2 * f for x, f in zip(self.XS, [1.05, 0.97, 1.02, 0.99])]
        assert 1.9 < ba.fit_loglog_slope(self.XS, ys) < 2.1

    def test_too_few_points_raises(self):
        with pytest.raises(ValueError):
            ba.fit_loglog_slope([100], [1.0])

    def test_length_mismatch_raises(self):
        with pytest.raises(ValueError):
            ba.fit_loglog_slope([1, 2, 3], [1, 2])


# ---------- make_row và các nhóm thí nghiệm (gióng hàng giả) ----------
@pytest.fixture
def fake_align(monkeypatch):
    calls = {"dna": [], "protein": []}

    def dna(a, b):
        calls["dna"].append((len(a), len(b)))
        return a, b, 0

    def protein(a, b, matrix, gap):
        calls["protein"].append((len(a), len(b), matrix, gap))
        return a, b, 0

    monkeypatch.setattr(ba.global_alignment, "global_align", dna)
    monkeypatch.setattr(ba.protein_align, "global_align", protein)
    return calls


class TestMakeRow:
    def test_columns_and_cells(self):
        row = ba.make_row("dna", 10, 20, lambda: None, repeats=1)
        assert list(row) == COLUMNS
        assert row["cells"] == 11 * 21

    def test_time_per_cell_consistent(self):
        row = ba.make_row("dna", 10, 10, lambda: sum(range(500)), repeats=2)
        assert row["time_per_cell_us"] == pytest.approx(
            row["time_s"] / row["cells"] * 1e6)

    def test_peak_memory_is_number(self):
        row = ba.make_row("dna", 5, 5, lambda: [0] * 1000, repeats=1)
        assert isinstance(row["peak_memory_kb"], float)
        assert row["peak_memory_kb"] > 0


class TestBenchmarkGroups:
    def test_dna_rows(self, fake_align):
        rows = ba.benchmark_dna([10, 20, 40], repeats=1, seed=0)
        assert [r["n"] for r in rows] == [10, 20, 40]
        assert all(r["kind"] == "dna" and r["m"] == r["n"] for r in rows)
        assert [r["cells"] for r in rows] == [121, 441, 1681]
        assert all(set(r) == set(COLUMNS) for r in rows)

    def test_dna_inputs_have_requested_length(self, fake_align):
        ba.benchmark_dna([30], repeats=1, seed=0)
        assert set(fake_align["dna"]) == {(30, 30)}

    def test_protein_rows_and_arguments(self, fake_align):
        matrix = {"fake": 1}
        rows = ba.benchmark_protein([15, 30], repeats=1, seed=0, matrix=matrix, gap=-7)
        assert [r["kind"] for r in rows] == ["protein", "protein"]
        assert [r["n"] for r in rows] == [15, 30]
        # ma trận và điểm gap phải được chuyển nguyên vẹn cho hàm gióng hàng
        assert all(c[2] is matrix and c[3] == -7 for c in fake_align["protein"])

    def test_protein_default_gap_is_minus_4(self, fake_align):
        ba.benchmark_protein([10], repeats=1, seed=0, matrix={})
        assert fake_align["protein"][0][3] == -4

    def test_real_row(self, fake_align):
        rows = ba.benchmark_real("ACGT" * 5, "ACGT" * 6, repeats=1)
        assert len(rows) == 1
        r = rows[0]
        assert r["kind"] == "real" and r["m"] == 20 and r["n"] == 24
        assert r["cells"] == 21 * 25

    def test_same_seed_same_inputs(self, fake_align):
        ba.benchmark_dna([25], repeats=1, seed=5)
        first = list(fake_align["dna"])
        fake_align["dna"].clear()
        ba.benchmark_dna([25], repeats=1, seed=5)
        assert fake_align["dna"] == first


# ---------- ghi CSV ----------
@pytest.mark.skipif(not hasattr(ba, "write_csv"), reason="chưa viết write_csv")
class TestWriteCsv:
    def rows(self, fake_align):
        return ba.benchmark_dna([10, 20], repeats=1, seed=0)

    def test_roundtrip(self, tmp_path, fake_align):
        rows = self.rows(fake_align)
        path = tmp_path / "out" / "bench.csv"        # thư mục con chưa tồn tại
        ba.write_csv(rows, str(path))
        with open(path, newline="") as f:
            back = list(csv.DictReader(f))
        assert len(back) == 2
        assert [r["n"] for r in back] == ["10", "20"]
        assert float(back[0]["time_s"]) == pytest.approx(rows[0]["time_s"])

    def test_header_has_8_columns_in_order(self, tmp_path, fake_align):
        path = tmp_path / "b.csv"
        ba.write_csv(self.rows(fake_align), str(path))
        with open(path, newline="") as f:
            assert next(csv.reader(f)) == COLUMNS