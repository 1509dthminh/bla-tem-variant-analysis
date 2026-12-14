# note: ngoài BLOSUM62, còn có thể dùng Grantham
# bản chất BLOSUM62: điểm tương đồng từ dữ liệu tiến hóa
# Grantham: khoảng cách từ tính chất hóa lí

#=== đo mức thay đổi của protein biến thể so với tham chiếu
# tính chất hóa lí 
import csv
from protein_align import check_protein,load_blosum62,global_align,protein_stats

CLASSES = {"aliphatic": "AGILPV", "aromatic": "FWY", "sulfur": "CM",
           "hydroxyl": "ST", "basic": "RHK", "acidic": "DE", "amide": "NQ"}
# theo chemical (mạch bên của aa là loại nhóm hóa học nào)
AA_TO_CLASS = {aa: name for name, aas in CLASSES.items() for aa in aas}
ANNOT_COLS = ("blosum62", "class_change", "label", "known_site")

def _check_aa(aa):
    if not isinstance(aa,str) or len(aa)!=1: raise ValueError("chuỗi aa không hợp lệ")
    check_protein(aa)

def aa_class(aa:str) -> str:
    # tên nhóm hóa học của aa 
    _check_aa(aa)
    return AA_TO_CLASS[aa]
    
def class_change(aa_old,aa_new):
    if aa_class(aa_old)==aa_class(aa_new): return "same"
    old = aa_class(aa_old)
    new = aa_class(aa_new)
    return f"{old}->{new}"

def substitution_score(aa_old,aa_new,matrix):
    _check_aa(aa_old)
    _check_aa(aa_new)
    return matrix[aa_old][aa_new]

# đánh số ambler (dành riêng cho nhóm B-lactamase)
def seq_to_ambler(pos:int)->int:
    # quy đổi vị trí đếm trên protein thành vị trí chuaant theo hệ thống đánh ố Ambler
    if pos<1: raise ValueError("pos phải >=1")
    if pos <=236: return pos+2
    if pos<=249: return pos+3
    return pos+4

def mutation_label(aa_old:str,pos:int,aa_new:str)->str:
    # nhãn theo hệ số Ambler
    return f"{aa_old}{seq_to_ambler(pos)}{aa_new}"

def load_reference(path) -> set:
    # input: reference_mutations.csv; cột vị trí là aa_position_seq (cũ: aa_position)
    ref = set()
    with open(path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            pos = row.get("aa_position_seq") or row.get("aa_position")
            if pos is None or not str(pos).strip():
                raise KeyError("reference_mutations.csv cần cột aa_position_seq (hoặc aa_position)")
            ref.add((int(pos),
                     row["aa_old"].strip().upper(),
                     row["aa_new"].strip().upper()))
    return ref

def known_site(pos:int,aa_old:str,aa_new:str,reference)->str:
    # check xem 1 đột biến cụ thể có nằm trong list đb đã đc công bố không
    if (pos,aa_old,aa_new) in reference:
        return mutation_label(aa_old,pos,aa_new)    
    return ""

def annotate_row(row:dict,D,reference=None)->dict:
    # bổ sung chú thích vào dòng đột biến
    out = dict(row)
    for c in ANNOT_COLS:
        out[c]=""
    if row["type"]!="missense": return out
    # chỉ đb thay thế mới có thể tính điểm BLOSUM62 hay thay đổi nhóm hóa học
    pos = int(row["aa_position"])
    old, new = row["aa_old"], row["aa_new"]
    out["blosum62"] = substitution_score(old, new, D)
    out["class_change"] = class_change(old, new)
    out["label"] = mutation_label(old, pos, new)
    if reference is not None:
        out["known_site"] = known_site(pos, old, new, reference)
    return out

def compare_variant(ref_prot:str,var_prot:str,D,gap:int=-4)->dict:
    # gióng hàng, return các chỉ số đánh giá mức độ tương đồng giữa 2 seq
    score,ax,ay = global_align(ref_prot,var_prot,D,gap)
    length, matches, mismatches, gaps, identity, similarity = protein_stats(ax, ay, D)
    return {
        "score": score, "length": length, "matches": matches,
        "mismatches": mismatches, "gaps": gaps,
        "identity": identity, "similarity": similarity,
        "aligned_ref": ax, "aligned_var": ay,
    }
