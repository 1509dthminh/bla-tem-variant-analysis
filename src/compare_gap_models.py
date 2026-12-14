# so sánh gióng hàng protein gap tuyến tính và gap affine cho TEM-1 và từng biến thể
#  
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from align_affine import global_align_affine

def read_blosum(path):
    rows = [l.split() for l in Path(path).read_text().splitlines()
            if l.strip() and not l.lstrip().startswith("#")]
    cols = rows[0]
    return {r[0]: {c: int(v) for c, v in zip(cols, r[1:])} for r in rows[1:]}

def read_fasta_dict(path):
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name and line.strip():
            out[name].append(line.strip())
    return {k: "".join(v).upper().rstrip("*") for k, v in out.items()}

def count_alignment(a, b):
    gaps = a.count("-") + b.count("-")
    mism = sum(1 for x, y in zip(a, b) if x != "-" and y != "-" and x != y)
    return gaps, mism

def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)

def compare_all(ref_name, prot, blosum, open_gap, extend_gap, linear_gap):
    ref = prot[ref_name]
    rows = []
    names = sorted(n for n in prot if n != ref_name)
    for k, name in enumerate(names, 1):
        v = prot[name]
        s_l, a_l, b_l = global_align_affine(ref, v, blosum, linear_gap, linear_gap)
        s_a, a_a, b_a = global_align_affine(ref, v, blosum, open_gap, extend_gap)
        g_l, m_l = count_alignment(a_l, b_l)
        g_a, m_a = count_alignment(a_a, b_a)
        same_len = len(v) == len(ref)
        ham = hamming(ref, v) if same_len else ""
        rows.append({
            "variant": name, "len_ref": len(ref), "len_variant": len(v), "hamming": ham,
            "score_linear": s_l, "gaps_linear": g_l, "mismatch_linear": m_l,
            "score_affine": s_a, "gaps_affine": g_a, "mismatch_affine": m_a,
            "alignment_changed": (a_l, b_l) != (a_a, b_a),
            # với cặp cùng độ dài, gióng hàng đúng = không gap và số mismatch = Hamming
            "linear_consistent": (g_l == 0 and m_l == ham) if same_len else "",
            "affine_consistent": (g_a == 0 and m_a == ham) if same_len else "",
        })
        if k % 20 == 0:
            print(f"  ... {k}/{len(names)}", file=sys.stderr)
    return rows

def local_view(a, b, flank=4):
    """Cắt đoạn quanh cụm khác biệt dày nhất (các cột khác nhau cách nhau <= 3 cột), để dán vào báo cáo."""
    idx = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    if not idx:
        return "", ""
    clusters, cur = [], [idx[0]]
    for i in idx[1:]:
        if i - cur[-1] <= 3:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    clusters.append(cur)
    best = max(clusters, key=len)               # nhiều cột nhất; hòa thì cụm đầu tiên
    lo, hi = max(0, best[0] - flank), min(len(a), best[-1] + flank + 1)
    return a[lo:hi], b[lo:hi]

def sensitivity(ref, var, blosum, opens, extend):
    rows = []
    for o in opens:
        s, a, b = global_align_affine(ref, var, blosum, o, extend)
        g, m = count_alignment(a, b)
        la, lb = local_view(a, b)
        rows.append({"gap_open": o, "gap_extend": extend, "d": abs(o) - abs(extend),
                     "e": abs(extend), "score": s, "gaps": g, "mismatch": m,
                     "ref_window": la, "variant_window": lb})
    return rows


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Đã ghi {path} ({len(rows)} dòng)")


def main(argv=None):
    ap = argparse.ArgumentParser(description="So sánh gap tuyến tính và affine trên các biến thể TEM")
    ap.add_argument("--proteins", default="results/proteins.fasta")
    ap.add_argument("--blosum", default="data/blosum62.txt")
    ap.add_argument("--ref", default="TEM-1")
    ap.add_argument("--open", dest="open_gap", type=int, default=-12)
    ap.add_argument("--extend", type=int, default=-4)
    ap.add_argument("--linear-gap", type=int, default=-4)
    ap.add_argument("--sensitivity", metavar="VARIANT",
                    help="chỉ chạy bảng nhạy cảm theo gap_open cho một biến thể (vd. TEM-125)")
    ap.add_argument("--open-min", type=int, default=-12)
    ap.add_argument("--open-max", type=int, default=-4)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    prot = read_fasta_dict(args.proteins)
    if args.ref not in prot:
        sys.exit(f"Không thấy {args.ref} trong {args.proteins}. Tên có: {list(prot)[:5]} ...")
    blosum = read_blosum(args.blosum)

    if args.sensitivity:
        if args.sensitivity not in prot:
            sys.exit(f"Không thấy {args.sensitivity} trong {args.proteins}")
        opens = range(args.open_max, args.open_min - 1, -1)
        rows = sensitivity(prot[args.ref], prot[args.sensitivity], blosum, opens, args.extend)
        out = args.out or f"results/gap_sensitivity_{args.sensitivity.lower().replace('-', '')}.csv"
        write_csv(out, rows)
        for r in rows:
            print(f"open={r['gap_open']:>4}  d={r['d']:>2}  score={r['score']}  "
                  f"gaps={r['gaps']}  mismatch={r['mismatch']}  {r['ref_window']} / {r['variant_window']}")
        return

    rows = compare_all(args.ref, prot, blosum, args.open_gap, args.extend, args.linear_gap)
    write_csv(args.out or "results/gap_model_comparison.csv", rows)
    changed = [r["variant"] for r in rows if r["alignment_changed"]]
    bad_lin = [r["variant"] for r in rows if r["linear_consistent"] is False]
    bad_aff = [r["variant"] for r in rows if r["affine_consistent"] is False]
    print(f"Số biến thể: {len(rows)}")
    print(f"Gióng hàng đổi khi chuyển tuyến tính -> affine: {changed}")
    print(f"Không nhất quán với Hamming (tuyến tính): {bad_lin}")
    print(f"Không nhất quán với Hamming (affine):     {bad_aff}")


if __name__ == "__main__":
    main()
