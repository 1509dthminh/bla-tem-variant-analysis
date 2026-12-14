# gap afine đối với TEM-125
# thuật toán Gotoh
from typing import Dict, Tuple
NEG = -10**9

def build_score_matrix(a, b, sub, gap_open=-12, gap_extend=-4):
    m, n = len(a), len(b)
    M = [[NEG]*(n+1) for _ in range(m+1)]
    X = [[NEG]*(n+1) for _ in range(m+1)]
    Y = [[NEG]*(n+1) for _ in range(m+1)]
    M[0][0] = 0
    for i in range(1, m+1):
        X[i][0] = gap_open + (i-1)*gap_extend
    for j in range(1, n+1):
        Y[0][j] = gap_open + (j-1)*gap_extend
    for i in range(1, m+1):
        for j in range(1, n+1):
            s = sub[a[i-1]][b[j-1]]
            M[i][j] = s + max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1])
            X[i][j] = max(M[i-1][j]+gap_open, X[i-1][j]+gap_extend, Y[i-1][j]+gap_open)
            Y[i][j] = max(M[i][j-1]+gap_open, Y[i][j-1]+gap_extend, X[i][j-1]+gap_open)
    return M, X, Y

def traceback_global(a, b, M, X, Y, sub, gap_open=-12, gap_extend=-4):
    i, j = len(a), len(b)
    mats = {"M": M, "X": X, "Y": Y}
    state = max("MXY", key=lambda k: (mats[k][i][j], k == "M"))
    best = mats[state][i][j]
    oa, ob = [], []
    while i > 0 or j > 0:
        cur = mats[state][i][j]
        if state == "M":
            oa.append(a[i-1]); ob.append(b[j-1])
            target = cur - sub[a[i-1]][b[j-1]]
            prev = next(k for k in "MXY" if mats[k][i-1][j-1] == target)
            i, j, state = i-1, j-1, prev
        elif state == "X":
            oa.append(a[i-1]); ob.append("-")
            opt = {"M": M[i-1][j]+gap_open, "X": X[i-1][j]+gap_extend, "Y": Y[i-1][j]+gap_open}
            prev = next(k for k in "MXY" if opt[k] == cur)
            i, state = i-1, prev
        else:
            oa.append("-"); ob.append(b[j-1])
            opt = {"M": M[i][j-1]+gap_open, "Y": Y[i][j-1]+gap_extend, "X": X[i][j-1]+gap_open}
            prev = next(k for k in "MXY" if opt[k] == cur)
            j, state = j-1, prev
    return "".join(reversed(oa)), "".join(reversed(ob)), best

def alignment_score(A, B, sub, open_gap=-12, extend_gap=-4):
    sc = 0; ga = gb = False
    for x, y in zip(A, B):
        if x == "-":
            sc += extend_gap if ga else open_gap; ga, gb = True, False
        elif y == "-":
            sc += extend_gap if gb else open_gap; ga, gb = False, True
        else:
            sc += sub[x][y]; ga = gb = False
    return sc

def global_align_affine(xx, yy, sub, open_gap=-12, extend_gap=-4):
    M, X, Y = build_score_matrix(xx, yy, sub, open_gap, extend_gap)
    A, B, best = traceback_global(xx, yy, M, X, Y, sub, open_gap, extend_gap)
    sc = alignment_score(A, B, sub, open_gap, extend_gap)
    assert sc == best, (sc, best)
    return sc, A, B