import sys
sys.path.insert(0, '.')
from gfq import span_size_Fq, ilog
def Nj(F, sig, c, j):
    r = 1; x = c
    for _ in range(j):
        r = F.mul(r, x); x = sig(x)
    return r
def blocks_rank(F, q, gam, lens):
    out = []; o = 0
    for L in lens:
        out.append(ilog(span_size_Fq(F, q, gam[o:o + L]), q)); o += L
    return out
