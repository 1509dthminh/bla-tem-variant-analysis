import csv
import sys
from pathlib import Path
from collections import defaultdict
from translate_orf import translate_codon

# === đọc data + tính tọa độ codon
# list đột biến của từng biến thể
def load_mutations_csv(file):
    result = defaultdict(list)
    with open(file,"r",encoding="utf-8",newline="") as f:
        reader = csv.DictReader(f)
        # dòng đầu tiên làm key
        # mỗi row là một dict
        for row in reader:
            var_name = row["variant"]
            mutation = {
                "position": int(row["position"]),
                "ref": row["ref"],
                "alt": row["alt"],
                "type": row["type"],
                "length": int(row["length"])
            }
            result[var_name].append(mutation)
    r = dict(result)        
    return r        

# biết một base thuộc codon nào, đứng thứ mấy trong codon
def codon_of(position:int) -> tuple:
    if position <1: raise ValueError("position phải >=1")
    codon_index = (position-1)//3 +1 
    offset = (position-1)%3
    return codon_index,offset

# lấy 3 base của codon thứ k
def get_codon(cds_seq,k):
    if k>len(cds_seq)//3 or k<1 : raise ValueError("k vượt quá số codon")
    seq = cds_seq[(k-1)*3:(k-1)*3+3]
    return seq

# ===gom nhóm + phân loại đột biến

# gom các thay thế nằm chung một codon
def group_by_codon(subs: list) -> dict:
    result = defaultdict(list)
    # dict rỗng với mỗi key là một list rỗng
    # sub là một dict
    for sub in subs:
        codon_index,_ = codon_of(sub["position"])
        result[codon_index].append(sub)
    return dict(result)
# biết 1 codon đổi thế nào và đổi thành loại gì
def classify_codon_change(cds_seq, k:int,subs:list):
    old = get_codon(cds_seq,k)
    new = list(old)
    for s in subs:
        _, offset = codon_of(s["position"])
        if old[offset] != s["ref"]:
            raise ValueError("ref không khớp base thật")
        new[offset] = s["alt"]
    new_codon = "".join(new)
    aa_old = translate_codon(old)
    aa_new = translate_codon(new_codon)
    if k==1 and new_codon != "ATG":
        mut_type = "start_lost"
    elif aa_old == "*" and aa_new !="*": mut_type="stop_lost"
    elif aa_new =="*" and aa_old !="*": mut_type = "nonsense"
    elif aa_old ==aa_new: mut_type="synonymous"
    else: mut_type = "missense"
    dna_pos = ";".join(str(s["position"]) for s in subs)

    return {
        "aa_position": k,
        "codon_old": old,
        "codon_new": new_codon,
        "aa_old": aa_old,
        "aa_new": aa_new,
        "type": mut_type,
        "dna_position": dna_pos,
        "length": len(subs)
    }

def classify_indel(m:dict):
    if m["length"]%3==0:
        ttype = "inframe_"+m["type"]
    else: ttype = "frameshift"
    index = m["position"] if m["type"]=="deletion" else m["position"]+1
    return {
        "aa_position":codon_of(index)[0],
        "codon_old": "",
        "codon_new": "",
        "aa_old":"",
        "aa_new":"","type":ttype,
        "dna_position":str(m["position"]),
        "length":m["length"]
    }

def merge_nearby_indels(ms:list,max_dist=3):
    mms = sorted(ms, key=lambda item: item["position"])
    out = []
    for m in mms:
        if len(out)!=0 and out[-1]["type"]==m["type"]:
            end = out[-1]["_end"]
            gap = m["position"]-end-1
            if gap<=max_dist:
                out[-1]["length"]+=m["length"]
                if m["type"]=="deletion":
                    out[-1]["_end"]=m["position"]+m["length"]-1
                else: out[-1]["_end"]=m["position"]
                continue
        m_copy = dict(m)
        if m_copy["type"]=="deletion":
            m_copy["_end"]=m_copy["position"]+m_copy["length"]-1
        else:
            m_copy["_end"]=m_copy["position"]
        out.append(m_copy)
    for item in out:
        item.pop("_end",None)
    return out

def classify_variant(cds:str, muts:list, variant_name:str) -> list:
    subs = [m for m in muts if m["type"]=="substitution"]
    indels = [m for m in muts if m["type"]!="substitution"]
    
    rows = []
    for k, group in group_by_codon(subs).items():
        rows.append(classify_codon_change(cds, k, group))
    for m in merge_nearby_indels(indels):
        rows.append(classify_indel(m))
    for r in rows:
        r["variant"]=variant_name
    return sorted(rows, key=lambda r: r["aa_position"])

#== check chéo (áp đột biến & đối chiếu protein)
def apply_mutations(cds: str, muts: list) -> str:
    s = list(cds)
    # giảm dần theo position; nếu cùng position thì insertion (ưu tiên 0) đứng trước các loại khác (ưu tiên 1)
    sorted_muts = s
    orted(
        muts,
        key=lambda m: (-m["position"], 0 if m["type"] == "insertion" else 1)
    )
    
    for m in sorted_muts:
        pos = m["position"]
        m_type = m["type"]
        if m_type == "substitution":
            if s[pos-1] != m["ref"]:
                raise ValueError(f"Substitution tại {pos}: ref không khớp")
            s[pos-1] =m["alt"]  
        elif m_type == "deletion":
            length = m["length"]
            deleted_seq = "".join(s[pos - 1 : pos - 1 + length])
            if deleted_seq!= m["ref"]:
                raise ValueError(f"Deletion tại {pos}: ref không khớp")
            del s[pos-1 :pos-1+length]
        elif m_type == "insertion":
            # Xen các base alt vào ngay sau vị trí pos (pos = 0 -> đầu chuỗi)
            s[pos:pos] = list(m["alt"])
            
    return "".join(s)


def verify_against_protein(cds: str, muts: list, variant_protein: str) -> bool:
    dna = apply_mutations(cds, muts)
    aa_list = []
    for i in range(0, len(dna) - 2, 3):
        aa = translate_codon(dna[i : i + 3])
        if aa=="*": break
        aa_list.append(aa)
    translated_p = "".join(aa_list)
    return translated_p == variant_protein
