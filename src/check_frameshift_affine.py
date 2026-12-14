import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import simulate_mutants as sm
from align_affine import global_align_affine
from call_mutations import call_mutations
from classify_mutations import apply_mutations, classify_variant
from fasta_io import normalize, read_fasta

DNA = "ACGT"
SUB = {a: {b: (2 if a == b else -1) for b in DNA} for a in DNA}


def regenerate(ref, seed, n, case_id):
    kind, idx = case_id.rsplit("_", 1)
    idx = int(idx)
    rng = random.Random(seed)
    for k in sm.KINDS:
        for i in range(n):
            variant, truth = sm.make_case(ref, k, rng)
            if k == kind and i == idx:
                return variant, truth
    raise SystemExit(f"Không có ca {case_id} với n={n}")


def run_with(aligner, ref, variant):
    score, ax, ay = aligner(ref, variant)
    muts = [{k: m[k] for k in sm.MUT_KEYS} for m in call_mutations(ax, ay, "SIM")]
    rows = classify_variant(ref, muts, "SIM")
    return {"score": score, "muts": muts, "rows": rows, "rebuilt": apply_mutations(ref, muts)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="data/clean/TEM-1.fasta")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--case", default="frameshift_086")
    ap.add_argument("--open", dest="open_gap", type=int, default=-6)
    ap.add_argument("--extend", type=int, default=-2)
    args = ap.parse_args(argv)

    _, ref = read_fasta(args.ref)
    ref = normalize(ref)
    variant, truth = regenerate(ref, args.seed, args.n, args.case)
    print("Đáp án:", truth)

    runs = {
        "tuyến tính (pipeline hiện tại)": lambda r, v: sm.global_align(r, v),
        f"affine open={args.open_gap} extend={args.extend}":
            lambda r, v: global_align_affine(r, v, SUB, args.open_gap, args.extend),
    }
    for name, fn in runs.items():
        res = run_with(fn, ref, variant)
        ok, why, _, _ = sm.judge(truth, res, variant, ref)
        print(f"\n[{name}] điểm={res['score']}")
        print("  đột biến gọi được:", [(m["type"], m["position"], m["length"]) for m in res["muts"]])
        print("  loại sau phân loại:", [r.get("type") for r in res["rows"]])
        print("  =>", "ĐÚNG" if ok else f"SAI: {why}")


if __name__ == "__main__":
    main()
