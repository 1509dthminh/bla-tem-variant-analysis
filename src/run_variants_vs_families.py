# identity của 231 biến thể với TEM-1 và với từng protein của đại diện họ khác
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_gap_models import read_blosum, read_fasta_dict


def nw_linear(a, b, sub, g=-4):
    """Needleman-Wunsch tuyến tính; trả về (điểm, gióng hàng a, gióng hàng b)."""
    m, n = len(a), len(b)
    D = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        D[i][0] = i * g
    for j in range(1, n + 1):
        D[0][j] = j * g
    for i in range(1, m + 1):
        ai, Di, Dp, row = a[i - 1], D[i], D[i - 1], sub[a[i - 1]]
        for j in range(1, n + 1):
            Di[j] = max(Dp[j - 1] + row[b[j - 1]], Dp[j] + g, Di[j - 1] + g)
    i, j, oa, ob = m, n, [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and D[i][j] == D[i - 1][j - 1] + sub[a[i - 1]][b[j - 1]]:
            oa.append(a[i - 1]); ob.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and D[i][j] == D[i - 1][j] + g:
            oa.append(a[i - 1]); ob.append("-"); i -= 1
        else:
            oa.append("-"); ob.append(b[j - 1]); j -= 1
    return D[m][n], "".join(reversed(oa)), "".join(reversed(ob))


def identity(a, b):
    same = sum(1 for x, y in zip(a, b) if x == y and x != "-")
    return same / len(a)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", default="results/proteins.fasta")
    ap.add_argument("--families", default="results/family_proteins.fasta")
    ap.add_argument("--blosum", default="data/blosum62.txt")
    ap.add_argument("--ref", default="TEM-1")
    ap.add_argument("--out", default="results/variants_vs_families.csv")
    args = ap.parse_args(argv)

    prot = read_fasta_dict(args.proteins)
    fam = read_fasta_dict(args.families)
    blosum = read_blosum(args.blosum)
    ref = prot[args.ref]
    others = [n for n in fam if n != args.ref]
    variants = sorted(n for n in prot if n != args.ref)

    # identity của từng họ khác với TEM-1 (để so sánh)
    fam_vs_ref = {}
    for o in others:
        _, a, b = nw_linear(ref, fam[o], blosum)
        fam_vs_ref[o] = identity(a, b)

    rows = []
    for k, v in enumerate(variants, 1):
        _, a, b = nw_linear(ref, prot[v], blosum)
        row = {"variant": v, "identity_TEM-1": round(identity(a, b), 6)}
        for o in others:
            _, a, b = nw_linear(prot[v], fam[o], blosum)
            row[f"identity_{o}"] = round(identity(a, b), 6)
        row["closest"] = max(["TEM-1"] + others, key=lambda n: row[f"identity_{n}"])
        rows.append(row)
        if k % 20 == 0:
            print(f"  ... {k}/{len(variants)}", file=sys.stderr)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Đã ghi {args.out} ({len(rows)} dòng)")

    cols = ["TEM-1"] + others
    print(f"{'họ':10} {'min':>8} {'mean':>8} {'max':>8}   (TEM-1 vs họ này)")
    for c in cols:
        vals = [r[f"identity_{c}"] for r in rows]
        extra = f"{fam_vs_ref[c]:.6f}" if c in fam_vs_ref else "-"
        print(f"{c:10} {min(vals):8.4f} {sum(vals)/len(vals):8.4f} {max(vals):8.4f}   {extra}")
    n_ok = sum(1 for r in rows if r["closest"] == "TEM-1")
    print(f"Số biến thể gần TEM-1 hơn mọi họ khác: {n_ok}/{len(rows)}")
    if n_ok < len(rows):
        print("Ngoại lệ:", [(r["variant"], r["closest"]) for r in rows if r["closest"] != "TEM-1"])


if __name__ == "__main__":
    main()