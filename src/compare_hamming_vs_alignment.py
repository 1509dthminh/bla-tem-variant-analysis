#so sánh identity tính bằng Hamming với identity tính bằng gióng hàng, trên các cặp biến thể.
import argparse
import csv
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_gap_models import read_blosum, read_fasta_dict
from run_variants_vs_families import identity, nw_linear

def hamming_identity(a, b):
    return 1 - sum(1 for x, y in zip(a, b) if x != y) / len(a)

def read_names(identity_csv):
    with open(identity_csv, encoding="utf-8") as f:
        return [row[0] for row in list(csv.reader(f))[1:] if row]

def compare_pairs(names, prot, blosum):
    rows, n_diff_len = [], 0
    for x, y in itertools.combinations(names, 2):
        a, b = prot[x], prot[y]
        if len(a) != len(b):
            n_diff_len += 1
            continue
        _, aa, bb = nw_linear(a, b, blosum)
        ih, ia = hamming_identity(a, b), identity(aa, bb)
        gaps = aa.count("-") + bb.count("-")
        rows.append({"variant_a": x, "variant_b": y, "length": len(a),
                     "identity_hamming": round(ih, 6), "identity_alignment": round(ia, 6),
                     "gaps_in_alignment": gaps, "agree": abs(ih - ia) < 1e-9})
    return rows, n_diff_len


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", default="results/proteins.fasta")
    ap.add_argument("--blosum", default="data/blosum62.txt")
    ap.add_argument("--identity-csv", default="results/protein_identity.csv")
    ap.add_argument("--all", action="store_true", help="dùng tất cả biến thể trong proteins.fasta")
    ap.add_argument("--out", default="results/hamming_vs_alignment.csv")
    args = ap.parse_args(argv)

    prot = read_fasta_dict(args.proteins)
    blosum = read_blosum(args.blosum)
    if args.all or not Path(args.identity_csv).exists():
        if not args.all:
            print(f"Không thấy {args.identity_csv}; dùng tất cả biến thể trong {args.proteins}", file=sys.stderr)
        names = sorted(prot)
    else:
        names = read_names(args.identity_csv)
    missing = [n for n in names if n not in prot]
    if missing:
        sys.exit(f"Không có trong proteins.fasta: {missing}")

    rows, n_diff_len = compare_pairs(names, prot, blosum)
    n_total = len(names) * (len(names) - 1) // 2
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    agree = [r for r in rows if r["agree"]]
    differ = [r for r in rows if not r["agree"]]
    print(f"Đã ghi {args.out}")
    print(f"Số biến thể: {len(names)}; tổng số cặp: {n_total}")
    print(f"Cặp khác độ dài (Hamming không dùng được): {n_diff_len}")
    print(f"Cặp cùng độ dài: {len(rows)}")
    print(f"  hai cách cho identity giống hệt nhau: {len(agree)}/{len(rows)}")
    print(f"  khác nhau: {len(differ)}/{len(rows)}")
    for r in differ:
        print(f"    {r['variant_a']} - {r['variant_b']}: Hamming {r['identity_hamming']} "
              f"vs gióng hàng {r['identity_alignment']} ({r['gaps_in_alignment']} gap)")
    if any(r["gaps_in_alignment"] == 0 and not r["agree"] for r in rows):
        print("CẢNH BÁO: có cặp không gap mà hai identity vẫn khác nhau - kiểm tra lại!")


if __name__ == "__main__":
    main()