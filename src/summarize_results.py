import argparse
import csv
import os
import sys
from collections import Counter

REF = "TEM-1"

DNA_COLS = ["variant", "position", "ref", "alt", "type", "length"]
PROT_COLS = ["variant", "aa_position", "aa_old", "aa_new", "type"]
CMP_COLS = ["variant", "length", "mismatches", "gaps", "identity",
            "similarity", "n_missense"]
def read_csv_rows(path, required=()):
    """Đọc CSV thành list dict; báo lỗi rõ nếu thiếu file hoặc thiếu cột."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"không thấy file: {path}")
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: thiếu cột {missing}")
        return list(reader)


def read_fasta_names(path):
    """Tên các bản ghi trong FASTA (từ đầu tiên sau '>'), theo thứ tự trong file."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"không thấy file: {path}")
    names = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError(f"{path}: dòng '>' không có tên")
                names.append(tokens[0])
    return names


# ---------- tiện ích ----------
def mean(values):
    values = list(values)
    if not values:
        raise ValueError("mean của danh sách rỗng")
    return sum(values) / len(values)


def count_by(rows, key):
    """Đếm số dòng theo giá trị của một cột."""
    return Counter(r[key] for r in rows)


def group_types(rows):
    """variant -> tập các giá trị cột 'type'."""
    out = {}
    for r in rows:
        out.setdefault(r["variant"], set()).add(r["type"])
    return out


def compute_summary(fasta_names, ref, dna_rows, prot_rows, cmp_rows):
    """Trả về list (metric, value, note). 5 số chính nằm ở đầu danh sách."""
    variants = [n for n in fasta_names if n != ref]
    dna_types = count_by(dna_rows, "type")
    prot_types = count_by(prot_rows, "type")
    ident = [float(r["identity"]) for r in cmp_rows]
    sim = [float(r["similarity"]) for r in cmp_rows]
    worst = min(cmp_rows, key=lambda r: float(r["identity"]))
    worst_id = float(worst["identity"])
    n_tied = sum(1 for r in cmp_rows if float(r["identity"]) == worst_id)
    with_indel = {r["variant"] for r in dna_rows if r["type"] != "substitution"}

    out = [
        ("n_variants", len(variants), f"số biến thể so với {ref} (không tính {ref})"),
        ("n_dna_mutations", len(dna_rows), "số dòng trong mutations_dna.csv"),
        ("n_missense", prot_types.get("missense", 0), "số codon sai nghĩa"),
        ("mean_identity", round(mean(ident), 6), "identity protein trung bình"),
        ("most_different_variant", worst["variant"],
         f"identity thấp nhất = {worst_id:.6f}"
         + (f" ({n_tied} biến thể cùng giá trị, lấy cái đầu tiên)" if n_tied > 1 else "")),
        # --- số phụ ---
        ("min_identity", round(min(ident), 6), ""),
        ("max_identity", round(max(ident), 6), ""),
        ("mean_similarity", round(mean(sim), 6), "similarity = giống hoặc BLOSUM62 > 0"),
        ("n_codon_changes", len(prot_rows), "số dòng trong mutations_protein.csv"),
        ("n_variants_with_indel", len(with_indel), "biến thể có chèn/xóa ở mức DNA"),
    ]
    for t in ("substitution", "insertion", "deletion"):
        out.append((f"dna_{t}", dna_types.get(t, 0), ""))
    for t, c in sorted(prot_types.items()):
        out.append((f"codon_{t}", c, ""))
    return out


# ---------- 3 phép kiểm tra chéo ----------
def _result(name, details, n_checked, note=""):
    return {"name": name, "ok": not details, "details": details,
            "n_checked": n_checked, "note": note}


def check_row_count(cmp_rows, fasta_names, ref):
    """Kiểm tra 1: protein_compare có đúng một dòng cho mỗi biến thể trong proteins.fasta."""
    details = []
    if ref not in fasta_names:
        details.append(f"proteins.fasta không chứa {ref}")
    dup_fasta = [n for n, c in Counter(fasta_names).items() if c > 1]
    for n in dup_fasta:
        details.append(f"proteins.fasta: tên {n} xuất hiện nhiều lần")
    got = [r["variant"] for r in cmp_rows]
    for n, c in Counter(got).items():
        if c > 1:
            details.append(f"protein_compare: {n} xuất hiện {c} lần")
    expected, got_set = set(fasta_names) - {ref}, set(got)
    for n in sorted(expected - got_set):
        details.append(f"{n}: có trong proteins.fasta nhưng thiếu trong protein_compare")
    for n in sorted(got_set - expected):
        details.append(f"{n}: có trong protein_compare nhưng không có trong proteins.fasta")
    return _result("1. số dòng protein_compare = số biến thể trong proteins.fasta",
                   details, len(expected),
                   f"{len(got)} dòng, {len(expected)} biến thể (không tính {ref})")


def check_missense_total(cmp_rows, prot_rows):
    """Kiểm tra 2: n_missense từng biến thể = số dòng missense trong mutations_protein."""
    per = Counter(r["variant"] for r in prot_rows if r["type"] == "missense")
    details, total_cmp = [], 0
    seen = set()
    for r in cmp_rows:
        v, n = r["variant"], int(r["n_missense"])
        seen.add(v)
        total_cmp += n
        if per.get(v, 0) != n:
            details.append(f"{v}: n_missense={n} nhưng mutations_protein có "
                           f"{per.get(v, 0)} dòng missense")
    for v in sorted(set(per) - seen):
        details.append(f"{v}: có {per[v]} dòng missense nhưng không có dòng trong protein_compare")
    return _result("2. tổng n_missense = số dòng missense trong mutations_protein",
                   details, len(cmp_rows),
                   f"tổng n_missense = {total_cmp}, số dòng missense = {sum(per.values())}")


def check_mismatches_vs_missense(cmp_rows, dna_rows, prot_rows):
    """Kiểm tra 3: biến thể chỉ có thay thế (và chỉ đồng nghĩa/sai nghĩa) thì
    mismatches = n_missense và gaps = 0. Biến thể có chèn/xóa/vô nghĩa… bị loại."""
    dna_t, prot_t = group_types(dna_rows), group_types(prot_rows)
    details, n_checked, excluded = [], 0, []
    for r in cmp_rows:
        v = r["variant"]
        if dna_t.get(v, {"substitution"}) != {"substitution"} or \
           not prot_t.get(v, set()) <= {"synonymous", "missense"}:
            excluded.append(v)
            continue
        n_checked += 1
        mm, ms, gaps = int(r["mismatches"]), int(r["n_missense"]), int(r["gaps"])
        if mm != ms or gaps != 0:
            details.append(f"{v}: mismatches={mm}, n_missense={ms}, gaps={gaps}")
    return _result("3. biến thể chỉ có thay thế: mismatches = n_missense, gaps = 0",
                   details, n_checked,
                   f"đã kiểm tra {n_checked}, loại {len(excluded)} biến thể có "
                   f"chèn/xóa/vô nghĩa/mất start/mất stop")


# ---------- ghi và in ----------
def write_summary(summary, path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value", "note"])
        w.writerows(summary)


def print_report(checks, summary, max_lines=15):
    print("== 5 số chính ==")
    for metric, value, note in summary[:5]:
        print(f"  {metric:24s} {value}   {note}")
    print("\n== Kiểm tra chéo ==")
    for c in checks:
        print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['name']}")
        print(f"       {c['note']}")
        for line in c["details"][:max_lines]:
            print(f"       - {line}")
        if len(c["details"]) > max_lines:
            print(f"       ... và {len(c['details']) - max_lines} dòng lệch khác")


def run(results_dir, ref=REF):
    p = lambda name: os.path.join(results_dir, name)
    fasta_names = read_fasta_names(p("proteins.fasta"))
    dna_rows = read_csv_rows(p("mutations_dna.csv"), DNA_COLS)
    prot_rows = read_csv_rows(p("mutations_protein.csv"), PROT_COLS)
    cmp_rows = read_csv_rows(p("protein_compare.csv"), CMP_COLS)
    summary = compute_summary(fasta_names, ref, dna_rows, prot_rows, cmp_rows)
    checks = [check_row_count(cmp_rows, fasta_names, ref),
              check_missense_total(cmp_rows, prot_rows),
              check_mismatches_vs_missense(cmp_rows, dna_rows, prot_rows)]
    write_summary(summary, p("summary.csv"))
    return summary, checks


def main(argv=None):
    ap = argparse.ArgumentParser(description="Gom số liệu của cả pipeline và kiểm tra chéo giữa các file")
    ap.add_argument("--results", default="results", help="thư mục results (mặc định: results)")
    ap.add_argument("--ref", default=REF, help="tên biến thể tham chiếu (mặc định: TEM-1)")
    args = ap.parse_args(argv)
    summary, checks = run(args.results, args.ref)
    print_report(checks, summary)
    return 0 if all(c["ok"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())