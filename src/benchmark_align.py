# đo thời gian + bộ nhớ của 2 hàm gióng hàng (DNA và protein) theo độ dài seq 

import random
import tracemalloc
import time
import global_alignment
import protein_align
import csv,math,os
import matplotlib 
matplotlib.use("Agg") # vẽ luôn ra file
import matplotlib.pyplot as plt

# sinh dữ liệu
ALPHABET = ["A","T","G","C"]
def random_dna(n,rng)->str:
    if n<0: raise ValueError("length phải >=0")
    return "".join(rng.choices(ALPHABET,k=n))

AA = "ACDEFGHIKLMNPQRSTVWY"
def random_protein(m,rng)->str:
    if m<0: raise ValueError("length phải >=0")
    return "".join(rng.choices(AA,k=m))

# đo
def time_call(fn,repeats):
    fn()
    best_time = float("inf")
    for i in range(repeats):
        start = time.perf_counter()
        fn()
        end = time.perf_counter()
        if end -start <best_time: best_time = end-start
    return best_time

def peak_memory_kb(fn):
    tracemalloc.start()
    fn()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return peak/1024

def make_row(kind,m,n,fn,repeats):
    cells = (m+1)*(n+1)
    t = time_call(fn,repeats)
    return {
        "kind": kind, "m": m, "n": n, "cells": cells,
        "repeats": repeats, "time_s": t,
        "time_per_cell_us": t / cells * 1e6,
        "peak_memory_kb": peak_memory_kb(fn),
    }
# các nhóm thí nghiệm
def benchmark_dna(sizes,repeats,seed):
    rng = random.Random(seed)
    rows = []
    for n in sizes:
        a = random_dna(n,rng)
        b = random_dna(n,rng)
        fn = lambda: global_alignment.global_align(a,b)
        fn()
        rows.append(make_row("dna",n,n,fn,repeats))
    return rows

def benchmark_protein(sizes,repeats,seed,matrix,gap=-4):
    rng = random.Random(seed)
    rows = []
    for n in sizes:
        a = random_protein(n, rng)
        b = random_protein(n, rng)
        fn = lambda: protein_align.global_align(a, b, matrix, gap)   # SỬA
        fn()
        rows.append(make_row("protein", n, n, fn, repeats))
    return rows

# một điểm đối chứng so với dữ liệu thật
def benchmark_real(ref,var,repeats):
    fn = lambda: global_alignment.global_align(ref,var)
    fn()
    return [make_row("real", len(ref),len(var),fn,repeats)]

# hồi quy tuyến tính trên log xs, log ys
def fit_loglog_slope(xs,ys):
    if len(xs)!=len(ys) or len(xs)<2:
        raise ValueError("cần ít nhất 2 điểm, xs và ys cùng độ dài")
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx)/len(lx)
    my = sum(ly)/len(ly)
    num = sum((a-mx)*(b-my) for a,b in zip(lx,ly))
    den = sum((a-mx)**2 for a in lx)
    return num/den

# vẽ log-log 
def plot_runtime(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    for kind, marker in (("dna", "o"), ("protein", "s")):
        pts = sorted((r["n"], r["time_s"]) for r in rows if r["kind"] == kind)
        if pts:
            ax.plot(*zip(*pts), marker=marker, label=kind)
    real = [r for r in rows if r["kind"] == "real"]
    if real:
        ax.scatter([r["n"] for r in real], [r["time_s"] for r in real],
                   marker="*", s=140, color="k", label="TEM-1 vs biến thể", zorder=5)
    dna = sorted((r["n"], r["time_s"]) for r in rows if r["kind"] == "dna")
    if dna:                                   # đường tham chiếu O(n^2)
        n0, t0 = dna[0]
        ns = [n0, dna[-1][0]]
        ax.plot(ns, [t0 * (n / n0) ** 2 for n in ns], "--", color="gray",
                label="độ dốc 2 (O(n²))")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("seq length n (m = n)")
    ax.set_ylabel("time (s)")
    ax.set_title("Tgian gióng hàng toàn cục theo length")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)

FIELDS = ["kind", "m", "n", "cells", "repeats",
          "time_s", "time_per_cell_us", "peak_memory_kb"]

def write_csv(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
def read_one_seq(path):
    with open(path) as f:
        return "".join(line.strip() for line in f if not line.startswith(">"))
def main():
    seed, repeats = 42, 3
    dna_sizes = [100, 200, 400, 800]
    prot_sizes = [50, 100, 200, 286]
    # nạp data
    matrix = protein_align.load_blosum62("data/blosum62.txt")   # SỬA: tên hàm của bạn
    ref = read_one_seq("data/clean/TEM-1.fasta")                    # SỬA: xem bên dưới
    var = read_one_seq("data/clean/TEM-3.fasta")
    rows = []
    rows += benchmark_dna(dna_sizes, repeats, seed)
    rows += benchmark_protein(prot_sizes, repeats, seed, matrix, gap=-4)
    rows += benchmark_real(ref, var, repeats)
    write_csv(rows, "results/benchmark_runtime.csv")
    plot_runtime(rows, "results/figures/runtime_vs_length.png")
    for kind in ("dna", "protein"):
        sel = [r for r in rows if r["kind"] == kind]
        s = fit_loglog_slope([r["n"] for r in sel], [r["time_s"] for r in sel])
        print(f"{kind}: độ dốc log-log = {s:.2f} (kỳ vọng ≈ 2)")

if __name__ == "__main__":
    main()