# check 231 biến thể còn giữ các vị trí xúc tác bảo tồn của B-lactamase lớp A không
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_gap_models import read_blosum, read_fasta_dict
from run_variants_vs_families import nw_linear

SITES = [("S70", 68, "S"), ("K73", 71, "K"), ("S130", 128, "S"), ("D131", 129, "D"),
         ("N132", 130, "N"), ("E166", 164, "E"), ("K234", 232, "K"), ("S235", 233, "S"),
         ("G236", 234, "G")]


def residue_map(ref_aln, var_aln):
    """Với mỗi vị trí 1-based của TEM-1 trả về aa tương ứng ở biến thể ('-' nếu bị xóa)."""
    out, pos = {}, 0
    for r, v in zip(ref_aln, var_aln):
        if r != "-":
            pos += 1
            out[pos] = v
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", default="results/proteins.fasta")
    ap.add_argument("--blosum", default="data/blosum62.txt")
    ap.add_argument("--ref", default="TEM-1")
    ap.add_argument("--out", default="results/motif_check.csv")
    args = ap.parse_args(argv)

    prot = read_fasta_dict(args.proteins)
    blosum = read_blosum(args.blosum)
    ref = prot[args.ref]
    for name, idx, aa in SITES:                       # kiểm tra chính TEM-1 trước
        assert ref[idx - 1] == aa, f"TEM-1 tại {name} là {ref[idx-1]}, không phải {aa}"

    rows = []
    for v in sorted(n for n in prot if n != args.ref):
        if prot[v] == ref:
            res = {i: ref[i - 1] for i in range(1, len(ref) + 1)}
        else:
            _, a, b = nw_linear(ref, prot[v], blosum)
            res = residue_map(a, b)
        lost = [f"{n}:{aa}->{res.get(idx, '-')}" for n, idx, aa in SITES if res.get(idx) != aa]
        rows.append({"variant": v, "n_sites_kept": len(SITES) - len(lost),
                     "lost": ";".join(lost), "all_kept": not lost})
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ok = sum(r["all_kept"] for r in rows)
    print(f"Đã ghi {args.out}; {ok}/{len(rows)} biến thể giữ đủ {len(SITES)} vị trí xúc tác")
    for r in rows:
        if not r["all_kept"]:
            print("  mất:", r["variant"], r["lost"])


if __name__ == "__main__":
    main()