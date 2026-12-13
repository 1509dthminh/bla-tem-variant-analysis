# aim: mô phỏng đột biến biết trước (đồng nghĩa ... lệch khung) trên TEM-1 thật, chạy pipeline, so với đáp án
import argparse
import csv
import random
import sys
from pathlib import Path

from Bio.Seq import Seq                      # dùng để kiểm tra độc lập với bảng mã của nhóm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from global_alignment import global_align
from call_mutations import call_mutations
from classify_mutations import apply_mutations, classify_variant
from fasta_io import normalize, read_fasta
from translate_orf import translate_codon

SUBSTITUTION_KINDS = ("synonymous", "missense", "nonsense", "start_lost", "stop_lost")
KINDS = SUBSTITUTION_KINDS + ("inframe_insertion", "inframe_deletion", "frameshift")
MUT_KEYS = ("position", "ref", "alt", "type", "length")


def make_case(ref, kind, rng):
    """Tạo (variant_dna, truth). truth biết trước nên không cần chạy pipeline để biết đáp án."""
    n_codons = len(ref) // 3            # tính cả codon stop (codon cuối)
    truth = {"kind": kind}
    if kind in SUBSTITUTION_KINDS:
        while True:
            if kind == "start_lost":
                k = 1
            elif kind == "stop_lost":
                k = n_codons
            else:                        # tránh codon start và stop để loại không bị phân loại thành loại khác
                k = rng.randint(2, n_codons - 1)
            codon_start = (k - 1) * 3
            orig_codon = ref[codon_start:codon_start + 3]
            orig_aa = translate_codon(orig_codon)
            candidates = []
            for offset in range(3):
                ori_base = orig_codon[offset]
                for b in "ACGT":
                    if b == ori_base:
                        continue
                    new_codon = orig_codon[:offset] + b + orig_codon[offset + 1:]
                    new_aa = translate_codon(new_codon)
                    if kind == "synonymous":
                        valid = new_aa == orig_aa
                    elif kind == "missense":
                        valid = new_aa != orig_aa and new_aa != "*"
                    elif kind == "nonsense":
                        valid = new_aa == "*"
                    elif kind == "start_lost":
                        valid = True
                    else:                # stop_lost
                        valid = new_aa != "*"
                    if valid:
                        candidates.append((codon_start + offset + 1, ori_base, b, new_codon, new_aa))
            if candidates:
                p, orig_base, alt_base, new_codon, new_aa = rng.choice(candidates)
                variant_dna = ref[:p - 1] + alt_base + ref[p:]
                truth.update(type="substitution", position=p, ref=orig_base, alt=alt_base,
                             length=1, aa_position=k, codon_new=new_codon, aa_new=new_aa)
                return variant_dna, truth
    if kind == "inframe_insertion":
        return _insertion(ref, 3, rng, truth)
    if kind == "inframe_deletion":
        return _deletion(ref, 3, rng, truth)
    if kind == "frameshift":
        L = rng.choice([1, 2, 4])
        if rng.choice(["insertion", "deletion"]) == "insertion":
            return _insertion(ref, L, rng, truth)
        return _deletion(ref, L, rng, truth)
    raise ValueError(f"Loại đột biến không hợp lệ: {kind}")


def _insertion(ref, L, rng, truth):
    p = rng.randint(30, len(ref) - 30)             # chèn sau base p (quy ước của call_mutations)
    ins = "".join(rng.choices("ACGT", k=L))
    truth.update(type="insertion", position=p, ref="-", alt=ins, length=L)
    return ref[:p] + ins + ref[p:], truth


def _deletion(ref, L, rng, truth):
    p = rng.randint(30, len(ref) - 30 - L)         # xóa L base bắt đầu từ base p (1-based)
    truth.update(type="deletion", position=p, ref=ref[p - 1:p - 1 + L], alt="-", length=L)
    return ref[:p - 1] + ref[p - 1 + L:], truth


def run_case(ref, variant_dna, truth):
    """Chạy pipeline thật: gióng hàng -> gọi đột biến -> phân loại -> dựng lại."""
    score, ax, ay = global_align(ref, variant_dna)
    muts = call_mutations(ax, ay, "SIM")
    muts = [{k: m[k] for k in MUT_KEYS} for m in muts]
    rows = classify_variant(ref, muts, "SIM")
    rebuilt = apply_mutations(ref, muts)
    return {"score": score, "muts": muts, "rows": rows, "rebuilt": rebuilt}


def judge(truth, result, variant_dna, ref):
    """Trả về (đúng?, lý do, rebuilt_ok, protein_ok)."""
    rebuilt_ok = result["rebuilt"] == variant_dna
    if not rebuilt_ok:
        return False, "rebuilt != variant_dna", False, False
    muts, rows, kind = result["muts"], result["rows"], truth["kind"]

    if truth["type"] == "substitution":
        if len(muts) != 1:
            return False, f"expected 1 mut, got {len(muts)}", True, False
        m = muts[0]
        if (m["type"] != "substitution" or m["position"] != truth["position"]
                or m["ref"] != truth["ref"] or m["alt"] != truth["alt"]):
            return False, (f"mut mismatch: got {m}, expected pos={truth['position']} "
                           f"{truth['ref']}>{truth['alt']}"), True, False
        if len(rows) != 1:
            return False, f"expected 1 annotated row, got {len(rows)}", True, False
        r = rows[0]
        if (r.get("type") != kind or r.get("aa_position") != truth["aa_position"]
                or r.get("codon_new") != truth["codon_new"]):
            return False, f"row annotation mismatch: got {r}", True, False

        p_ref = str(Seq(ref).translate())          # Biopython, độc lập với translate_codon của nhóm
        p_var = str(Seq(variant_dna).translate())
        idx = truth["aa_position"] - 1
        if kind == "synonymous":
            ok = p_var == p_ref
        elif kind == "missense":
            diffs = [i for i in range(min(len(p_ref), len(p_var))) if p_ref[i] != p_var[i]]
            ok = diffs == [idx] and p_var[idx] == truth["aa_new"]
        elif kind == "nonsense":
            ok = len(p_var.split("*")[0]) == idx
        elif kind == "stop_lost":
            ok = not p_var.endswith("*")
        else:                                       # start_lost
            ok = not p_var.startswith("M")
        if not ok:
            return False, f"Biopython: {kind} không khớp", True, False
        return True, "", True, True

    # chèn / xóa: không so vị trí (gióng hàng có thể trượt trong đoạn lặp), chỉ so loại, độ dài, dựng lại
    if not muts or any(m["type"] != truth["type"] for m in muts):
        return False, f"indel type mismatch: got {[m['type'] for m in muts]}", True, False
    total = sum(m["length"] for m in muts)
    if total != truth["length"]:
        return False, f"indel total length {total} != {truth['length']}", True, False
    if not rows or any(r.get("type") != kind for r in rows):
        return False, f"indel row type mismatch: got {[r.get('type') for r in rows]}", True, False
    delta = len(variant_dna) - len(ref)             # kiểm tra khung đọc từ độ dài, độc lập với pipeline
    frame_ok = abs(delta) == truth["length"] and ((delta % 3 == 0) == (kind != "frameshift"))
    if not frame_ok:
        return False, "độ dài chuỗi không khớp loại chèn/xóa", True, False
    return True, "", True, True


def simulate(ref, n_per_kind, seed):
    rng = random.Random(seed)
    out = []
    for kind in KINDS:
        for i in range(n_per_kind):
            variant, truth = make_case(ref, kind, rng)
            result = run_case(ref, variant, truth)
            ok, why, rebuilt_ok, protein_ok = judge(truth, result, variant, ref)
            out.append({
                "case_id": f"{kind}_{i:03d}", "kind": kind,
                "true_position": truth["position"], "ref": truth["ref"], "alt": truth["alt"],
                "called_type": ",".join(r.get("type", "") for r in result["rows"]),
                "called_position": ",".join(str(m.get("position", "")) for m in result["muts"]),
                "rebuilt_ok": rebuilt_ok, "protein_ok": protein_ok,
                "judgment": "đúng" if ok else "sai", "note": why})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Mô phỏng đột biến biết trước trên TEM-1 và kiểm tra pipeline")
    ap.add_argument("--n", type=int, default=20, help="số ca mỗi loại (mặc định 20)")
    ap.add_argument("--seed", type=int, default=42, help="seed ngẫu nhiên (mặc định 42)")
    ap.add_argument("--ref", default="data/clean/TEM-1.fasta")
    ap.add_argument("--out", default="results/simulation_results.csv")
    args = ap.parse_args(argv)

    _, ref = read_fasta(Path(args.ref))
    ref = normalize(ref)
    rows = simulate(ref, args.n, args.seed)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["case_id", "kind", "true_position", "ref", "alt", "called_type", "called_position",
              "rebuilt_ok", "protein_ok", "judgment", "note"]
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f"\n{'Loại':<20} | {'Số ca':<6} | {'Đúng':<6} | {'Sai':<6}")
    print("-" * 47)
    failed = []
    for kind in KINDS:
        kr = [r for r in rows if r["kind"] == kind]
        n_ok = sum(r["judgment"] == "đúng" for r in kr)
        print(f"{kind:<20} | {len(kr):<6} | {n_ok:<6} | {len(kr) - n_ok:<6}")
        failed += [r for r in kr if r["judgment"] == "sai"]
    print(f"\nseed={args.seed}, n={args.n} mỗi loại, tổng {len(rows)} ca -> {out}")
    if failed:
        print("\n--- CHI TIẾT CÁC CA SAI ---")
        for r in failed:
            print(f"[{r['case_id']}] {r['note']}")
        return 1
    print("Tất cả các ca đều đúng.")
    return 0


if __name__ == "__main__":
    sys.exit(main())