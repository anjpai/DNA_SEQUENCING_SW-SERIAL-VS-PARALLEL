#!/usr/bin/env python3
"""
smith_waterman.py — real local alignment algorithm
"""
def smith_waterman(s, t, match=2, mismatch=-1, gap=-2):
    m, n = len(s), len(t)
    H = [[0]*(n+1) for _ in range(m+1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, m+1):
        si = s[i-1]
        for j in range(1, n+1):
            sc_sub = H[i-1][j-1] + (match if si == t[j-1] else mismatch)
            sc_del = H[i-1][j] + gap
            sc_ins = H[i][j-1] + gap
            v = max(0, sc_sub, sc_del, sc_ins)
            H[i][j] = v
            if v > best:
                best, bi, bj = v, i, j
    return best, bi, bj
