# aim: gióng hàng từng biến thể với TEM-1 trên dữ liệu đã làm sạch, ghi mọi đột biến DNA ra results/mutations_dna.csv
import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from global_alignment import global_align
from call_mutations import call_mutations

REF = "TEM-1"
COLS = ["variant", "position", "ref", "alt", "type", "length"]
FASTA_EXT = {".fasta", ".fa", ".fna", ".fas"}


def read_fasta(path):
    # trả về list (tên, chuỗi) theo thứ tự trong file; tên = token đầu tiên sau '>'
    records, name, chunks = [], None, []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError(f"{path}: dòng '>' không có tên")
                name, chunks = tokens[0], []
            else:
                chunks.append(line.upper())
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def load_cds(input_path):
    # input_path là 1 file multi-FASTA hoặc 1 thư mục chứa các file FASTA (mỗi file 1 hoặc nhiều bản ghi)
    p = Path(input_path)
    if p.is_dir():
        files = sorted(x for x in p.iterdir() if x.suffix.lower() in FASTA_EXT)
    else:
        files = [p]
    if not files:
        raise FileNotFoundError(f"không có file FASTA nào trong {input_path}")
    cds = {}
    for fp in files:
        for name, seq in read_fasta(fp):
            if name in cds:
                raise ValueError(f"tên trùng '{name}' (file {fp})")
            if not re.fullmatch(r"[ACGT]+", seq):
                raise ValueError(f"{fp}: bản ghi {name} có ký tự ngoài A/C/G/T")
            cds[name] = seq
    return cds


def sort_key(name):
    m = re.search(r"(\d+)", name)
    return (int(m.group(1)) if m else 10**9, name)


def run(input_path, out_path):
    cds = load_cds(input_path)
    if REF not in cds:
        raise ValueError(f"Không tìm thấy trình tự tham chiếu '{REF}' trong {input_path}")

    ref_seq = cds[REF]
    variants = sorted((k for k in cds if k != REF), key=sort_key)

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    n_mut = 0
    with open(out_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=COLS)
        writer.writeheader()

        for var in variants:
            _score, aligned_ref, aligned_alt = global_align(ref_seq, cds[var])
            mutations = call_mutations(aligned_ref, aligned_alt, var)
            for m in mutations:
                row = {"variant": var, **{k: m[k] for k in COLS[1:]}}
                writer.writerow(row)
                n_mut += 1

    return len(variants), n_mut


def main():
    ap = argparse.ArgumentParser(description="Gióng hàng các biến thể với TEM-1 và ghi mutations_dna.csv")
    ap.add_argument("--input", default="data/clean", help="thư mục hoặc file multi-FASTA của CDS đã làm sạch")
    ap.add_argument("--out", default="results/mutations_dna.csv")
    a = ap.parse_args()
    n_var, n_mut = run(a.input, a.out)
    print(f"{n_var} biến thể, {n_mut} đột biến DNA -> {a.out}")


if __name__ == "__main__":
    main()
