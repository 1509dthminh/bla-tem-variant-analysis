# đo mức thay đổi protein
# use gap tuyến tính :-4
from typing import Dict, List, Tuple
def load_blosum62(path)-> Dict[str,Dict[str,int]]:
    # D["E"]["K"]=điểm E-K
    with open(path, 'r', encoding='utf-8') as file:
        lines = file.readlines()
        list_line = []
        for line in lines:
            if line.startswith("#") or line.strip()=="": continue
            list_line.append(line)
        title = list_line[0].split()
        D = {}
        for i in range(1,len(list_line)):
            parts = list_line[i].split()
            name = parts[0]
            values = parts[1:]
            if len(values) != len(title):
                raise ValueError()
            D[name] = {title[j]: int(values[j]) for j in range(len(title))}
        if set(D) != set(title):
            raise ValueError("các hàng cột của ma trận không cùng tập kí tự")
        for a in D:
            for b in D:
                if D[a][b] != D[b][a]:
                    raise ValueError(f"ma trận không đối xứng")
        return D

def check_protein(seq):
    valid = "ACDEFGHIKLMNPQRSTVWY"
    if not seq: raise ValueError("chuỗi aa rỗng")
    for s in seq: 
        if s not in valid: raise ValueError("chuỗi aa có kí tự không hợp lệ")
    

def build_score_matrix(
    x: str, y: str,D: Dict[str, Dict[str, int]], gap: int = -4) -> List[List[int]]:
    matrix = [[0]*(len(y)+1) for i in range(len(x)+1)]
    for i in range(1,len(x)+1):
      matrix[i][0]=matrix[i-1][0]+gap
    for j in range(1,len(y)+1):
      matrix[0][j]=matrix[0][j-1]+gap
    for i in range(1,len(x)+1):
      for j in range(1,len(y)+1):
        matrix[i][j]=max(matrix[i][j-1]+gap,matrix[i-1][j]+gap,matrix[i-1][j-1]+D[x[i-1]][y[j-1]])
    return matrix

def traceback_global(
    x: str, y: str, score_matrix: List[List[int]],D: Dict[str, Dict[str, int]],gap: int = -4) -> Tuple[str, str]:
    i = len(x)
    j = len(y)
    aligned_x = []
    aligned_y = []
    while(i>0 or j>0):
      if (i>0 and j>0)and(score_matrix[i][j]==score_matrix[i-1][j-1]+D[x[i-1]][y[j-1]]):
        aligned_x.append(x[i-1])
        aligned_y.append(y[j-1])
        i-=1
        j-=1
      else:
        if i>0 and (j==0 or score_matrix[i][j]==score_matrix[i-1][j]+gap):
          aligned_x.append(x[i-1])
          aligned_y.append("-")
          i-=1
        else:
          aligned_y.append(y[j-1])
          aligned_x.append("-")
          j-=1
    return "".join(reversed(aligned_x)), "".join(reversed(aligned_y))

def alignment_score(
    aligned_x: str, aligned_y: str,D: Dict[str, Dict[str, int]], gap: int = -4) -> int:
    if len(aligned_x)!= len(aligned_y): raise ValueError("2 chuỗi sau align không bằng nhau")
    score = 0
    for i in range(len(aligned_x)):
      if aligned_x[i]=="-" and aligned_y[i]=="-": raise ValueError("2 seq đều có gap sau align")
      elif aligned_x[i]=="-" or aligned_y[i]=="-": score+=gap
      else: score+= D[aligned_x[i]][aligned_y[i]]
    return score

def global_align(
    xx: str, yy: str,D: Dict[str, Dict[str, int]], gap: int = -4) -> Tuple[int, str, str]:
    check_protein(xx)
    check_protein(yy)
    matrix = build_score_matrix(xx,yy,D,gap=gap)
    trace_x,trace_y = traceback_global(xx,yy,matrix,D,gap=gap)
    score = alignment_score(trace_x,trace_y,D,gap=gap)
    return score,trace_x,trace_y

def remove_gaps(seq: str) -> str:
    return seq.replace("-", "")
def protein_stats(aligned_x,aligned_y,D):
    length = len(aligned_x)
    matches,mismatches,gaps,positives = 0,0,0,0
    for i in range(len(aligned_x)):
        if aligned_x[i]==aligned_y[i]: matches+=1
        elif aligned_x[i]=="-" or aligned_y[i]=="-": gaps+=1
        else: 
            mismatches+=1
            if D[aligned_x[i]][aligned_y[i]]>0: positives+=1 
    identity = matches/length
    similarity = (positives+matches)/length
    return (length,matches,mismatches,gaps,identity,similarity)
    